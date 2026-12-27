/* Real bundled iterator, simulated input and reference. No record payloads. */
#include <assert.h>
#include <stdlib.h>
#include <string.h>
#include "sam.h"
#include "faidx.h"

static int terminal, preceding, actual, fetched;
static BGZF dummy;

static int mock_read(BGZF *fp, bam1_t *b)
{
    b->core.tid = -1;
    if (preceding) { preceding = 0; return 1; }
    return terminal;
}

static bam_hdr_t *mock_header(BGZF *fp)
{
    bam_hdr_t *h = calloc(1, sizeof(*h));
    h->n_targets = 1;
    h->target_name = malloc(sizeof(char*));
    h->target_name[0] = strdup("mock");
    h->target_len = malloc(sizeof(uint32_t));
    h->target_len[0] = 2;
    return h;
}

faidx_t *fai_load(const char *path) { return (faidx_t*)&dummy; }
void fai_destroy(faidx_t *index) {}
int faidx_fetch_nseq(const faidx_t *index) { return 1; }
const char *faidx_iseq(const faidx_t *index, int i) { return "mock"; }
int faidx_seq_len(const faidx_t *index, const char *name) { return 2; }
char *fai_fetch(const faidx_t *index, const char *name, int *len)
{
    *len = actual;
    return actual < 0 ? NULL : strndup("??", actual);
}

static int mock_next(bam_mplp_t iter, int *tid, int *pos, int *n, const bam_pileup1_t **plp)
{
    if (!fetched++) {
        *tid = *pos = *n = 0;  /* request a reference, without any records */
        return 1;
    }
    return bam_mplp_auto(iter, tid, pos, n, plp);
}

#define bam_read1 mock_read
#define bam_hdr_read mock_header
#define bam_mplp_auto mock_next
#define bgzf_open(path, mode) (&dummy)
#define bgzf_close(fp) 0
#include "pileup.c"

int main(int argc, char **argv)
{
    char *args[] = {"pileup", "-C", "-f", "mock", "empty", NULL};
    terminal = atoi(argv[1]);
    preceding = atoi(argv[2]);
    actual = atoi(argv[3]);
    unsetenv("TRACS_COUNTS_FD");
    setenv("TRACS_COUNTS_PREFIX", "result", 1);
    return main_pileup(5, args);
}
