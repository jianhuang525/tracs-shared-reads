/* An in-memory format fixture with no reads or biological input files. */
#include <assert.h>
#include <stdio.h>
#include <stdint.h>
#include <string.h>
#include "minimap.h"

int mm_dbg_flag;
int main(void)
{
    uint32_t header[] = {1, 1, 0, 1, 0}, length = 8, count = 1, trailer = 0;
    uint64_t slot = 0, pair[] = {1, 0};
    unsigned char buf[128] = {0};
    FILE *out = fmemopen(buf, sizeof(buf), "wb");
    assert(out);
    assert(fwrite(MM_IDX_MAGIC, 1, 4, out) == 4);
    assert(fwrite(header, 4, 5, out) == 5);
    assert(fwrite("\003one", 1, 4, out) == 4);
    assert(fwrite(&length, 4, 1, out) == 1);
    assert(fwrite(&count, 4, 1, out) == 1);
    assert(fwrite(&slot, 8, 1, out) == 1);
    assert(fwrite(&count, 4, 1, out) == 1);
    assert(fwrite(pair, 8, 2, out) == 2);
    assert(fwrite(&trailer, 4, 1, out) == 1);
    long total = ftell(out);
    assert(total > 0 && !fclose(out));
    for (long size = 0; size <= total; ++size) {
        FILE *in = fmemopen(buf, size, "rb");
        assert(in);
        mm_idx_t *idx = mm_idx_load(in);
        assert((idx != NULL) == (size == total));
        mm_idx_destroy(idx);
        assert(!fclose(in));
    }
    return 0;
}
