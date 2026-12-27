/* Exercise the generated translation unit with names, empty jobs and mock I/O. */
#define main unused_mapper_main
#include "minimap2_shared.c"
#undef main

int mm_dbg_flag = 1;
unsigned char seq_comp_table[256];
void *km_init(void) { return NULL; }
void km_destroy(void *p) { assert(!p); }
double realtime(void) { return 0; }
double mm_event_identity(const mm_reg1_t *r) { abort(); }

static int fail_at, attempts, joined;
int __real_pthread_create(pthread_t *, const pthread_attr_t *, void *(*)(void*), void *);
int __real_pthread_join(pthread_t, void **);
int __wrap_pthread_create(pthread_t *id, const pthread_attr_t *attr, void *(*fn)(void*), void *arg)
{
    if (++attempts == fail_at) return EAGAIN;
    return __real_pthread_create(id, attr, fn, arg);
}
int __wrap_pthread_join(pthread_t id, void **result)
{
    ++joined;
    return __real_pthread_join(id, result);
}

static void clear_step(step_t *s)
{
    mm_tbuf_destroy(s->buf[0]);
    free(s->buf); free(s->reg); free(s->n_reg);
}

static void check_groups(void)
{
    pipeline_t p = {.n_threads = 1};
    mm_bseq1_t names[8] = {{.name="x"}, {.name="x"}, {.name="x"}, {.name="x"},
                           {.name="y"}, {.name="y"}, {.name="x"}, {.name="x"}};
    step_t s = {.seq = names, .n_seq = 8};
    prepare_shared_step(&p, &s, 1);
    assert(s.n_frag == 4);
    for (int f = 0; f < 4; ++f) assert(s.n_seg[f] == 2 && s.seg_off[f] == 2*f);
    int selection[] = {1, 3}, *sources;
    shared_candidates_t list = {.a = selection, .n = 2};
    step_t *compact = shared_compact_step(&p, &s, &list, &sources);
    assert(compact->n_frag == 2 && compact->n_seq == 4);
    assert(compact->n_seg[0] == 2 && compact->n_seg[1] == 2);
    assert(sources[0] == 2 && sources[1] == 3 && sources[2] == 6 && sources[3] == 7);
    clear_step(compact); free(compact->seq); free(compact); free(sources);
    clear_step(&s);
    for (int i = 0; i < 4; i += 2) {
        step_t part = {.seq = names + i, .n_seq = 2};
        prepare_shared_step(&p, &part, 1);
        assert(part.n_frag == 1 && part.n_seg[0] == 2 && part.seg_off[0] == 0);
        clear_step(&part);
    }
}

static void visit(void *data, long i, int tid)
{
    int *seen = data;
    __sync_fetch_and_add(&seen[i], 1);
}

static void *empty_stage(void *data, int step, void *input)
{
    assert(step == 0 && !input);
    __sync_fetch_and_add((int*)data, 1);
    return NULL;
}

static void check_threads(const char *kind)
{
    if (!strcmp(kind, "pipeline")) {
        int calls = 0;
        kt_pipeline(3, empty_stage, &calls, 3);
        assert(calls == (fail_at ? 0 : 3));
    } else if (!strcmp(kind, "for")) {
        int seen[16] = {0};
        kt_for(3, visit, seen, 16);
        if (!fail_at) for (int i = 0; i < 16; ++i) assert(seen[i] == 1);
    } else {
        pthread_t ids[3];
        shared_queue_t queues[3] = {0};
        int n = start_writers(ids, queues, 3);
        stop_writers(ids, queues, n);
    }
    assert(attempts == (fail_at ? fail_at : 3));
    assert(joined == (fail_at ? fail_at - 1 : 3));
    assert(shared_failed() == !!fail_at);
    if (fail_at) check_worker_errors("mock");
}

static void check_writer_failure(void)
{
    pthread_t ids[2];
    shared_queue_t queues[2] = {0};
    shared_target_t targets[2] = {{.sam = "missing-one"}, {.sam = "missing-two"}};
    for (int i = 0; i < 2; ++i) {
        shared_job_t *job = calloc(1, sizeof(*job));
        job->target = targets + i;
        job->step = calloc(1, sizeof(*job->step));
        job->batch = calloc(1, sizeof(*job->batch));
        job->batch->users = 1;
        assert(queue_job(&queues[i], job));
    }
    int n = start_writers(ids, queues, 2);
    shared_queue_t busy = {.pending = &(shared_job_t){0}};
    assert(!queue_job(&busy, &(shared_job_t){0}));
    stop_writers(ids, queues, n);
    assert(joined == 2 && !queues[0].pending && !queues[1].pending);
    shared_worker_error("unexpected secondary error", "ignored");
    check_worker_errors("incomplete BAM outputs");
}

static void check_file(const char *kind)
{
    shared_target_t target = {.sam = "output"};
    mm_idx_t header = {0};
    structured_bam_header(&header, &target, 0, NULL);
    structured_bam_t *out = structured_bam_append(&target);
    assert(out);
    sb_bytes(out, "mock", 4);
    structured_bam_close(out);
    off_t size = target.size;
    if (!strcmp(kind, "missing")) assert(!rename("output", "moved"));
    if (!strcmp(kind, "short")) assert(!truncate("output", size - 1));
    if (!strcmp(kind, "replaced")) {
        assert(!rename("output", "moved"));
        int fd = open("output", O_CREAT | O_EXCL | O_WRONLY, 0600);
        assert(fd >= 0 && !ftruncate(fd, size) && !close(fd));
    }
    structured_bam_finish(&target);
    assert(!strcmp(kind, "ok") && target.size == size + 28);
}

int main(int argc, char **argv)
{
    if (!strcmp(argv[1], "groups")) check_groups();
    else if (!strcmp(argv[1], "write-error")) check_writer_failure();
    else if (!strcmp(argv[1], "index")) {
        mm_idx_reader_t r = {.is_idx = 1};
        check_reference_reader(&r, "mock");
    } else if (argc == 3) {
        fail_at = atoi(argv[2]);
        check_threads(argv[1]);
    } else check_file(argv[1]);
    return 0;
}
