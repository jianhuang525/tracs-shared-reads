/* Exact index-membership routing. No occurrence-frequency filtering here. */
#include "khash.h"
KHASH_MAP_INIT_INT64(shared_route, size_t)
typedef struct { int reference; size_t next; } shared_posting_t;
typedef struct {
    khash_t(shared_route) *keys;
    shared_posting_t *postings;
    size_t n, m;
    int reference;
} shared_router_t;
typedef struct { size_t n, m; int *a; } shared_candidates_t;
void mm_idx_foreach_key(const mm_idx_t*, void (*)(uint64_t, void*), void*);

static void shared_add_key(uint64_t key, void *data)
{
    shared_router_t *router = data;
    int absent;
    khint_t k = kh_put(shared_route, router->keys, key, &absent);
    if (absent < 0) shared_error("out of memory", "routing keys");
    if (router->n == router->m) {
        router->m = router->m ? router->m * 2 : 1024;
        router->postings = realloc(router->postings, router->m * sizeof(*router->postings));
        if (!router->postings) shared_error("out of memory", "routing postings");
    }
    router->postings[router->n].reference = router->reference;
    router->postings[router->n].next = absent ? SIZE_MAX : kh_val(router->keys, k);
    kh_val(router->keys, k) = router->n++;
}

static void shared_candidate_push(shared_candidates_t *list, int fragment)
{
    if (list->n == list->m) {
        list->m = list->m ? list->m * 2 : 128;
        list->a = realloc(list->a, list->m * sizeof(*list->a));
        if (!list->a) shared_error("out of memory", "candidate fragments");
    }
    list->a[list->n++] = fragment;
}

static int shared_sketch_compatible(const pipeline_t *a, const pipeline_t *b)
{
    return a->mi->k == b->mi->k && a->mi->w == b->mi->w &&
        (a->mi->flag & MM_I_HPC) == (b->mi->flag & MM_I_HPC) &&
        a->opt->sdust_thres == b->opt->sdust_thres &&
        a->opt->pe_ori == b->opt->pe_ori && a->opt->max_qlen == b->opt->max_qlen;
}

/* Boundaries come from original groups, never re-group compacted QNAMEs. */
static step_t *shared_compact_step(pipeline_t *pipeline, const step_t *original,
                                  const shared_candidates_t *list, int **sources)
{
    size_t f;
    int j, off = 0;
    step_t *s = shared_alloc(1, sizeof(*s));
    s->p = pipeline;
    s->n_frag = list->n;
    for (f = 0; f < list->n; ++f) s->n_seq += original->n_seg[list->a[f]];
    s->seq = shared_alloc(s->n_seq, sizeof(*s->seq));
    *sources = shared_alloc(s->n_seq, sizeof(**sources));
    s->n_reg = shared_alloc(5 * s->n_seq, sizeof(int));
    s->seg_off = s->n_reg + s->n_seq;
    s->n_seg = s->seg_off + s->n_seq;
    s->rep_len = s->n_seg + s->n_seq;
    s->frag_gap = s->rep_len + s->n_seq;
    s->reg = shared_alloc(s->n_seq, sizeof(*s->reg));
    s->buf = shared_alloc(pipeline->n_threads, sizeof(*s->buf));
    for (j = 0; j < pipeline->n_threads; ++j) s->buf[j] = mm_tbuf_init();
    for (f = 0; f < list->n; ++f) {
        int source = list->a[f], count = original->n_seg[source];
        s->seg_off[f] = off;
        s->n_seg[f] = count;
        for (j = 0; j < count; ++j) {
            (*sources)[off] = original->seg_off[source] + j;
            s->seq[off] = original->seq[(*sources)[off]];
            ++off;
        }
    }
    return s;
}
