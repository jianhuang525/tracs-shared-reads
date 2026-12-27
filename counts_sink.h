/* NumPy side channel; the htsbox allele counting and stdout stay untouched. */
#include <stdint.h>
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <errno.h>

typedef struct {
    int fd, both, sync_disk;
    size_t bytes, header;
    void *mapping;
    double *values;
    size_t *offset;
} counts_sink_t;

static void counts_fail(const char *what)
{
    perror(what);
    exit(2);
}

static counts_sink_t counts_open(faidx_t *fai, bam_hdr_t *h, int valid_mode)
{
    counts_sink_t s;
    const char *prefix = getenv("TRACS_COUNTS_PREFIX");
    const char *fd_env = getenv("TRACS_COUNTS_FD");
    size_t total = 0;
    int i, j, nf;
    char *path, header[256], dict[192];
    /* Publish a readable NumPy header only after the input and stdout succeeded. */
    unsigned char magic[10] = {0,'N','U','M','P','Y',1,0,0,0};
    memset(&s, 0, sizeof(s));
    s.fd = -1;
    if (!prefix && !fd_env) return s;
    if (!fai || !valid_mode || sizeof(double) != 8 || *(char*)&(int){1} != 1) {
        fprintf(stderr, "Unsupported structured counts mode/platform\n"); exit(2);
    }
    s.both = !getenv("TRACS_COUNTS_BOTH_STRANDS") || strcmp(getenv("TRACS_COUNTS_BOTH_STRANDS"), "0");
    s.offset = (size_t*)malloc(h->n_targets * sizeof(size_t));
    if (!s.offset) counts_fail("counts offsets");
    for (j = 0; j < h->n_targets; ++j) s.offset[j] = SIZE_MAX;
    nf = faidx_fetch_nseq(fai);
    for (i = 0; i < nf; ++i) {
        const char *name = faidx_iseq(fai, i);
        int len = faidx_seq_len(fai, name);
        if (len < 0 || total > SIZE_MAX - (size_t)len) {
            fprintf(stderr,"Invalid reference length or total length overflow\n"); exit(2);
        }
        for (j = 0; j < h->n_targets; ++j)
            if (strcmp(name, h->target_name[j]) == 0) {
                if ((uint32_t)len != h->target_len[j]) { fprintf(stderr,"Reference length mismatch\n"); exit(2); }
                s.offset[j] = total;
            }
        total += len;
    }
    for (j = 0; j < h->n_targets; ++j)
        if (s.offset[j] == SIZE_MAX) { fprintf(stderr,"BAM contig missing from FASTA\n"); exit(2); }
    snprintf(dict, sizeof(dict), "{'descr': '<f8', 'fortran_order': False, 'shape': (%zu, 4), }", total);
    s.header = ((10 + strlen(dict) + 1 + 63) / 64) * 64;
    memset(header, ' ', s.header - 10);
    memcpy(header, dict, strlen(dict)); header[s.header - 11] = '\n';
    magic[8] = (s.header - 10) & 255; magic[9] = (s.header - 10) >> 8;
    if (total > (SIZE_MAX - s.header) / (4 * sizeof(double))) {
        fprintf(stderr,"Counts array size overflow\n"); exit(2);
    }
    s.bytes = s.header + total * 4 * sizeof(double);
    if ((off_t)s.bytes < 0 || (size_t)(off_t)s.bytes != s.bytes) {
        fprintf(stderr,"Counts file size exceeds off_t\n"); exit(2);
    }
    if (fd_env) {
        char *end;
        long inherited_fd;
        errno = 0;
        inherited_fd = strtol(fd_env, &end, 10);
        if (errno || end == fd_env || *end || inherited_fd < 0 || inherited_fd > INT_MAX) {
            fprintf(stderr,"Invalid TRACS_COUNTS_FD\n"); exit(2);
        }
        s.fd = dup((int)inherited_fd);
    } else {
        path = (char*)malloc(strlen(prefix) + 5);
        if (!path) counts_fail("counts path");
        sprintf(path, "%s.npy", prefix);
        s.fd = open(path, O_RDWR | O_CREAT | O_EXCL, 0666); free(path);
        s.sync_disk = 1;
    }
    if (s.fd < 0) counts_fail("open counts");
    if (ftruncate(s.fd, 0) || lseek(s.fd, 0, SEEK_SET) < 0 ||
        write(s.fd, magic, 10) != 10 || write(s.fd, header, s.header - 10) != (ssize_t)(s.header - 10) ||
        ftruncate(s.fd, (off_t)s.bytes)) counts_fail("write counts header");
    s.mapping = mmap(NULL, s.bytes, PROT_READ | PROT_WRITE, MAP_SHARED, s.fd, 0);
    if (s.mapping == MAP_FAILED) counts_fail("mmap counts");
    s.values = (double*)((char*)s.mapping + s.header);
    return s;
}

static int counts_reference_ok(const char *ref, int actual, uint32_t expected)
{
    if (ref && actual >= 0 && (uint32_t)actual == expected) return 1;
    fprintf(stderr, "Incomplete reference read (expected %u, received %d)\n", expected, ref ? actual : -1);
    return 0;
}

static void counts_put(counts_sink_t *s, const paux_t *aux, int tid, int pos, char ref)
{
    int i, previous = -1;
    if (!s->values || !strchr("ACGT", ref) || !ref) return;
    for (i = 0; i < aux->n_a; ++i) {
        const allele_t *a = &aux->a[i];
        int b, c1, c2;
        if ((int)a->k == previous) continue;
        previous = a->k;
        if (a->indel || a->is_del) continue;
        b = a->b == 1 ? 0 : a->b == 2 ? 1 : a->b == 4 ? 2 : a->b == 8 ? 3 : -1;
        if (b < 0) continue;
        c1 = aux->cnt_strand[a->k * 2]; c2 = aux->cnt_strand[a->k * 2 + 1];
        s->values[(s->offset[tid] + pos) * 4 + b] = (s->both && (!c1 || !c2)) ? 0.0 : (double)c1 + c2;
    }
}

static void counts_close(counts_sink_t *s, int complete)
{
    if (s->fd < 0) return;
    if (complete) *(unsigned char*)s->mapping = 0x93;
    if ((s->sync_disk && msync(s->mapping, s->bytes, MS_SYNC)) || munmap(s->mapping, s->bytes) || close(s->fd)) counts_fail("close counts");
    free(s->offset);
}
