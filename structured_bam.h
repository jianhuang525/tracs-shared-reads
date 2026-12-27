/* Direct BAM transport for the fixed TRACS minimap2 sr profile.
 * Preserve the eleven SAM fields plus NM and the rounded de filter tag.
 * Other descriptive minimap2 tags are not consumed by this pipeline.
 * SAM formatting rules are derived from minimap2 format.c (MIT license).
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <fcntl.h>
#include <unistd.h>
#include <limits.h>
#include <zlib.h>
#ifndef TRACS_BAM_U_CODE
#define TRACS_BAM_U_CODE 8
#endif

typedef struct {
    FILE *file;
    shared_target_t *target;
    int failed;
    size_t used;
    unsigned char raw[65280];
    unsigned char packed[65536];
} structured_bam_t;

static void sb_fail(structured_bam_t *out, const char *message)
{
    out->failed = 1;
    shared_worker_error(message, out->target->sam);
}

static void sb_write(structured_bam_t *out, const void *data, size_t length)
{
    if (fwrite(data, 1, length, out->file) != length)
        sb_fail(out, "cannot write BAM block");
    else out->target->size += length;
}

static void sb_u32(unsigned char *p, uint32_t v)
{
    p[0] = v; p[1] = v >> 8; p[2] = v >> 16; p[3] = v >> 24;
}

static void sb_flush(structured_bam_t *out)
{
    static const unsigned char head[18] = {31,139,8,4,0,0,0,0,0,255,6,0,66,67,2,0,0,0};
    z_stream stream;
    size_t length;
    int status;
    if (out->failed || !out->used) return;
    memset(&stream, 0, sizeof(stream));
    if (deflateInit2(&stream, 1, Z_DEFLATED, -15, 8, Z_DEFAULT_STRATEGY) != Z_OK) {
        sb_fail(out, "cannot initialize BAM deflate");
        return;
    }
    memcpy(out->packed, head, sizeof(head));
    stream.next_in = out->raw; stream.avail_in = (uInt)out->used;
    stream.next_out = out->packed + 18; stream.avail_out = 65536 - 26;
    status = deflate(&stream, Z_FINISH);
    length = 18 + stream.total_out + 8;
    if (deflateEnd(&stream) != Z_OK || status != Z_STREAM_END || length > 65536) {
        sb_fail(out, "cannot finish BAM deflate block");
        return;
    }
    out->packed[16] = (unsigned char)(length - 1);
    out->packed[17] = (unsigned char)((length - 1) >> 8);
    sb_u32(out->packed + length - 8, (uint32_t)crc32(0, out->raw, (uInt)out->used));
    sb_u32(out->packed + length - 4, (uint32_t)out->used);
    sb_write(out, out->packed, length);
    out->used = 0;
}

static void sb_bytes(structured_bam_t *out, const void *data, size_t length)
{
    const unsigned char *p = data;
    while (length && !out->failed) {
        size_t available = sizeof(out->raw) - out->used;
        size_t take = length < available ? length : available;
        memcpy(out->raw + out->used, p, take);
        out->used += take; p += take; length -= take;
        if (out->used == sizeof(out->raw)) sb_flush(out);
    }
}

static void sb_integer(structured_bam_t *out, uint32_t value)
{
    unsigned char bytes[4];
    sb_u32(bytes, value);
    sb_bytes(out, bytes, 4);
}

static int sb_matches(const shared_target_t *target, const struct stat *info)
{
    return S_ISREG(info->st_mode) && info->st_dev == target->device &&
           info->st_ino == target->inode && info->st_size == target->size;
}

/* Only the header may create the file. Each target belongs to one writer,
 * which tracks the expected size independently of the filesystem. */
static structured_bam_t *structured_bam_open(shared_target_t *target, int flags)
{
    int fd = open(target->sam, flags | O_NOFOLLOW | O_NONBLOCK, 0666);
    struct stat info;
    structured_bam_t *out;
    if (fd < 0 || fstat(fd, &info)) {
        if (fd >= 0) close(fd);
        shared_worker_error("cannot open structured BAM", target->sam);
        return NULL;
    }
    if (flags & O_CREAT) {
        target->device = info.st_dev;
        target->inode = info.st_ino;
        target->size = 0;
    }
    if (!sb_matches(target, &info) || (!(flags & O_CREAT) && target->size <= 0)) {
        close(fd);
        shared_worker_error("BAM replaced or length changed", target->sam);
        return NULL;
    }
    out = calloc(1, sizeof(*out));
    if (!out || !(out->file = fdopen(fd, "wb"))) {
        close(fd);
        free(out);
        shared_worker_error("cannot initialize BAM stream", target->sam);
        return NULL;
    }
    out->target = target;
    return out;
}

static void structured_bam_close(structured_bam_t *out)
{
    struct stat info;
    sb_flush(out);
    if (fclose(out->file) != 0 || lstat(out->target->sam, &info) || !sb_matches(out->target, &info))
        sb_fail(out, "cannot verify closed BAM");
    free(out);
}

static structured_bam_t *structured_bam_append(shared_target_t *target)
{
    return structured_bam_open(target, O_WRONLY | O_APPEND);
}

static void structured_bam_header(const mm_idx_t *mi, shared_target_t *target, int argc, char **argv)
{
    const char *path = target->sam;
    structured_bam_t *out;
    uint32_t i;
    size_t length = strlen("@HD\tVN:1.6\tSO:unsorted\n");
    char *text, *cursor;
    (void)argc; (void)argv;
    for (i = 0; i < mi->n_seq; ++i) {
        if (!mi->seq[i].name || mi->seq[i].len > INT32_MAX)
            shared_error("unsupported BAM reference", path);
        length += strlen(mi->seq[i].name) + 40;
    }
    if (length > INT32_MAX) shared_error("BAM header too large", path);
    text = shared_alloc(length + 1, 1);
    cursor = text + sprintf(text, "@HD\tVN:1.6\tSO:unsorted\n");
    for (i = 0; i < mi->n_seq; ++i)
        cursor += sprintf(cursor, "@SQ\tSN:%s\tLN:%u\n", mi->seq[i].name, mi->seq[i].len);
    out = structured_bam_open(target, O_WRONLY | O_CREAT | O_EXCL);
    if (!out) {
        free(text);
        check_worker_errors("cannot create BAM header");
        return;
    }
    sb_bytes(out, "BAM\1", 4);
    sb_integer(out, (uint32_t)(cursor - text));
    sb_bytes(out, text, cursor - text);
    sb_integer(out, mi->n_seq);
    for (i = 0; i < mi->n_seq; ++i) {
        size_t n = strlen(mi->seq[i].name) + 1;
        sb_integer(out, (uint32_t)n); sb_bytes(out, mi->seq[i].name, n);
        sb_integer(out, mi->seq[i].len);
    }
    free(text);
    structured_bam_close(out);
    check_worker_errors("incomplete BAM header");
}

static void structured_bam_finish(shared_target_t *target)
{
    static const unsigned char eof[28] = {31,139,8,4,0,0,0,0,0,255,6,0,66,67,2,0,27,0,3,0,0,0,0,0,0,0,0,0};
    structured_bam_t *out = structured_bam_append(target);
    if (out) {
        sb_write(out, eof, sizeof(eof));
        structured_bam_close(out);
    }
    check_worker_errors("incomplete BAM output, cannot finalize EOF");
}

static const mm_reg1_t *sb_primary(int n, const mm_reg1_t *regs)
{
    int i;
    for (i = 0; i < n; ++i) if (regs[i].sam_pri) return regs + i;
    return NULL;
}

static unsigned sb_base(unsigned char ch)
{
    /* Same alphabet as htslib seq_nt16_table, including digit aliases. */
    switch (ch) {
        case '=': return 0;
        case 'A': case 'a': case '0': return 1;
        case 'C': case 'c': case '1': return 2;
        case 'M': case 'm': return 3;
        case 'G': case 'g': case '2': return 4;
        case 'R': case 'r': return 5;
        case 'S': case 's': return 6;
        case 'V': case 'v': return 7;
        case 'T': case 't': case '3': return 8;
        case 'U': case 'u': return TRACS_BAM_U_CODE;
        case 'W': case 'w': return 9;
        case 'Y': case 'y': return 10;
        case 'H': case 'h': return 11;
        case 'K': case 'k': return 12;
        case 'D': case 'd': return 13;
        case 'B': case 'b': return 14;
        default: return 15;
    }
}

static unsigned sb_bin(uint32_t beg, uint32_t end)
{
    if (end <= beg) end = beg + 1;
    --end;
    if ((beg >> 14) == (end >> 14)) return 4681 + (beg >> 14);
    if ((beg >> 17) == (end >> 17)) return 585 + (beg >> 17);
    if ((beg >> 20) == (end >> 20)) return 73 + (beg >> 20);
    if ((beg >> 23) == (end >> 23)) return 9 + (beg >> 23);
    if ((beg >> 26) == (end >> 26)) return 1 + (beg >> 26);
    return 0;
}

static void structured_bam_record(structured_bam_t *out, const mm_idx_t *mi,
    const mm_bseq1_t *t, int seg_idx, int reg_idx, int n_seg,
    const int *n_regss, const mm_reg1_t *const *regss, int64_t opt_flag, int rep_len)
{
    const mm_reg1_t *r = &regss[seg_idx][reg_idx], *next = NULL;
    int flag = n_seg > 1 ? 1 : 0;
    int32_t mtid = -1, mpos = -1, tlen = 0;
    int clip[2], clip_op, qstart, qlen, i, n_cigar;
    size_t name_len, data_len, offset;
    unsigned char *data;
    float de;
    uint32_t de_bits;
    char rounded[16];
    (void)rep_len;
    if (!r->p || r->rid < 0 || (uint32_t)r->rid >= mi->n_seq || r->rs < 0) {
        sb_fail(out, "BAM transport requires mapped CIGAR records");
        return;
    }
    if (opt_flag & (MM_F_COPY_COMMENT | MM_F_LONG_CIGAR)) {
        sb_fail(out, "unsupported flags for fixed TRACS BAM transport");
        return;
    }
    if (r->rev) flag |= 0x10;
    if (r->parent != r->id) flag |= 0x100;
    else if (!r->sam_pri) flag |= 0x800;
    if (n_seg > 1) {
        int mate = (seg_idx + 1) % n_seg;
        next = sb_primary(n_regss[mate], regss[mate]);
        if (!next && n_regss[mate]) {
            sb_fail(out, "native fragment has no primary alignment");
            return;
        }
        if (r->proper_frag) flag |= 2;
        if (seg_idx == 0) flag |= 0x40;
        else if (seg_idx == n_seg - 1) flag |= 0x80;
        if (!next) flag |= 8;
        else if (next->rev) flag |= 0x20;
        if (next) {
            mtid = next->rid; mpos = next->rs;
            if (r->rid == next->rid) {
                int this5 = r->rev ? r->re - 1 : r->rs;
                int next5 = next->rev ? next->re - 1 : next->rs;
                tlen = next5 - this5;
                if (tlen > 0) ++tlen;
                else if (tlen < 0) --tlen;
            }
        } else { mtid = r->rid; mpos = r->rs; }
    }
    clip[0] = r->rev ? t->l_seq - r->qe : r->qs;
    clip[1] = r->rev ? r->qs : t->l_seq - r->qe;
    clip_op = (((flag & 0x800) || ((flag & 0x100) && (opt_flag & MM_F_SECONDARY_SEQ))) && !(opt_flag & MM_F_SOFTCLIP)) ? 5 : 4;
    n_cigar = r->p->n_cigar + (clip[0] > 0) + (clip[1] > 0);
    if (clip[0] < 0 || clip[1] < 0 || n_cigar > 65535) {
        sb_fail(out, "unsupported CIGAR for short-read BAM transport");
        return;
    }
    if ((flag & 0x900) == 0 || (opt_flag & MM_F_SOFTCLIP)) { qstart = 0; qlen = t->l_seq; }
    else if ((flag & 0x100) && !(opt_flag & MM_F_SECONDARY_SEQ)) { qstart = 0; qlen = 0; }
    else { qstart = r->qs; qlen = r->qe - r->qs; }
    name_len = n_seg > 1 ? (size_t)mm_qname_len(t->name) : strlen(t->name);
    if (name_len == 0 || name_len >= 255 || qlen < 0) {
        sb_fail(out, "invalid BAM name or sequence length");
        return;
    }
    data_len = name_len + 1 + 4 * (size_t)n_cigar + ((size_t)qlen + 1) / 2 + qlen + 14;
    if (data_len > INT32_MAX - 32) { sb_fail(out, "BAM record too large"); return; }
    data = calloc(data_len, 1);
    if (!data) { sb_fail(out, "cannot allocate BAM record"); return; }
    memcpy(data, t->name, name_len);
    offset = name_len + 1;
    if (clip[0]) { sb_u32(data + offset, (uint32_t)clip[0] << 4 | clip_op); offset += 4; }
    for (i = 0; i < (int)r->p->n_cigar; ++i) { sb_u32(data + offset, r->p->cigar[i]); offset += 4; }
    if (clip[1]) { sb_u32(data + offset, (uint32_t)clip[1] << 4 | clip_op); offset += 4; }
    for (i = 0; i < qlen; ++i) {
        unsigned char ch = t->seq[qstart + (r->rev ? qlen - i - 1 : i)];
        if (r->rev && ch < 128) ch = seq_comp_table[ch];
        data[offset + (i >> 1)] |= sb_base(ch) << ((~i & 1) << 2);
    }
    offset += ((size_t)qlen + 1) / 2;
    for (i = 0; i < qlen; ++i)
        data[offset + i] = t->qual ? (unsigned char)(t->qual[qstart + (r->rev ? qlen - i - 1 : i)] - 33) : 255;
    offset += qlen;
    memcpy(data + offset, "NMi", 3); offset += 3;
    sb_u32(data + offset, (uint32_t)(r->blen - r->mlen + r->p->n_ambi)); offset += 4;
    /* Keep native decimal rounding, then SAM float-tag conversion. */
    if (1.0 - mm_event_identity(r) == 0.0) strcpy(rounded, "0");
    else snprintf(rounded, sizeof(rounded), "%.4f", 1.0 - mm_event_identity(r));
    de = (float)strtod(rounded, NULL);
    memcpy(&de_bits, &de, sizeof(de_bits));
    memcpy(data + offset, "def", 3); offset += 3;
    sb_u32(data + offset, de_bits); offset += 4;
    if (offset != data_len) { free(data); sb_fail(out, "BAM record length mismatch"); return; }
    sb_integer(out, (uint32_t)(32 + data_len));
    sb_integer(out, r->rid); sb_integer(out, r->rs);
    sb_integer(out, sb_bin(r->rs, r->re) << 16 | r->mapq << 8 | (uint32_t)(name_len + 1));
    sb_integer(out, (uint32_t)flag << 16 | (uint32_t)n_cigar);
    sb_integer(out, qlen); sb_integer(out, mtid); sb_integer(out, mpos); sb_integer(out, tlen);
    sb_bytes(out, data, data_len);
    free(data);
}
