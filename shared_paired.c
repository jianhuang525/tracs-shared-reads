/* Appended to the matching upstream map.c. Original read fields are immutable. */
#include <limits.h>
#include <unistd.h>
#include <fcntl.h>
#include <pthread.h>
#include <zlib.h>

static void shared_error(const char *message, const char *path)
{
    fprintf(stderr, "[shared] ERROR %s: %s\n", message, path);
    exit(EXIT_FAILURE);
}

static void *shared_alloc(size_t count, size_t size)
{
    void *p = calloc(count, size);
    if (!p) shared_error("out of memory", "allocating mapper workspace");
    return p;
}

typedef struct {
    char *reference, *sam;
} shared_target_t;

typedef struct {
    mm_bseq1_t *seq;
    mm128_v *minimizers;
    char **sam_sequences;
    int n_frag;
    int n_seq, users;
} shared_batch_t;

typedef struct {
    pipeline_t *pipeline;
    step_t *step;
    shared_batch_t *batch;
    const char *path;
    uint64_t number;
    int reference;
    int *sources;
} shared_job_t;

typedef struct {
    pthread_mutex_t mutex;
    pthread_cond_t ready, space;
    shared_job_t *pending;
    int stop;
    double write_seconds;
} shared_queue_t;

static shared_target_t *read_targets(const char *manifest, int *n_targets)
{
    FILE *input = fopen(manifest, "r");
    shared_target_t *targets = NULL;
    char *line = NULL;
    size_t buffer = 0, capacity = 0;
    ssize_t length;
    if (!input) shared_error("cannot open target manifest", manifest);
    *n_targets = 0;
    while ((length = getline(&line, &buffer, input)) >= 0) {
        char *tab;
        while (length > 0 && (line[length-1] == '\n' || line[length-1] == '\r'))
            line[--length] = '\0';
        tab = strchr(line, '\t');
        if (!tab || tab == line || !tab[1] || strchr(tab+1, '\t'))
            shared_error("expected reference and SAM.gz paths separated by one tab", manifest);
        *tab++ = '\0';
        if ((size_t)*n_targets == capacity) {
            capacity = capacity ? capacity * 2 : 16;
            targets = realloc(targets, capacity * sizeof(*targets));
            if (!targets) shared_error("out of memory", manifest);
        }
        targets[*n_targets].reference = strdup(line);
        targets[*n_targets].sam = strdup(tab);
        if (!targets[*n_targets].reference || !targets[*n_targets].sam)
            shared_error("out of memory", manifest);
        ++*n_targets;
    }
    if (ferror(input) || !*n_targets) shared_error("cannot read targets", manifest);
    free(line);
    fclose(input);
    return targets;
}

#include "routing.c"
#include "structured_bam.h"

static void release_batch(shared_batch_t *batch)
{
    int i;
    if (__sync_sub_and_fetch(&batch->users, 1) != 0) return;
    for (i = 0; i < batch->n_seq; ++i) {
        free(batch->seq[i].name);
        free(batch->seq[i].seq);
        free(batch->seq[i].qual);
        free(batch->seq[i].comment);
    }
    free(batch->seq);
    for (i = 0; i < batch->n_seq; ++i) free(batch->sam_sequences[i]);
    free(batch->sam_sequences);
    for (i = 0; i < batch->n_frag; ++i) free(batch->minimizers[i].a);
    free(batch->minimizers);
    free(batch);
}

typedef struct {
    const step_t *step;
    mm128_v *minimizers;
    char **sam_sequences;
} shared_sketch_t;

static void sketch_shared_fragment(void *data, long i, int tid)
{
    shared_sketch_t *job = data;
    const step_t *s = job->step;
    const mm_mapopt_t *opt = s->p->opt;
    const char *qseqs[MM_MAX_SEG];
    int qlens[MM_MAX_SEG], j, sum = 0, off = s->seg_off[i];
    (void)tid;
    assert(s->n_seg[i] <= MM_MAX_SEG);
    for (j = 0; j < s->n_seg[i]; ++j) {
        qlens[j] = s->seq[off+j].l_seq;
        qseqs[j] = s->seq[off+j].seq;
        sum += qlens[j];
    }
    if (sum == 0 || (opt->max_qlen > 0 && sum > opt->max_qlen)) return;
    for (j = 0; j < s->n_seg[i]; ++j) {
        if (s->n_seg[i] == 2 && ((j == 0 && (opt->pe_ori>>1&1)) || (j == 1 && (opt->pe_ori&1)))) {
            mm_bseq1_t scratch = s->seq[off+j];
            scratch.seq = strdup(scratch.seq);
            scratch.qual = NULL;
            if (!scratch.seq) shared_error("out of memory", "shared sketch reverse complement");
            mm_revcomp_bseq(&scratch);
            qseqs[j] = scratch.seq;
        }
    }
    collect_minimizers(NULL, opt, s->p->mi, s->n_seg[i], qlens, qseqs, &job->minimizers[i]);
    for (j = 0; j < s->n_seg[i]; ++j) {
        if (qseqs[j] != s->seq[off+j].seq) {
            int k;
            const unsigned char *original = (const unsigned char*)s->seq[off+j].seq;
            for (k = 0; k < qlens[j]; ++k)
                if (seq_comp_table[seq_comp_table[original[k]]] != original[k]) break;
            if (k < qlens[j]) {
                /* Native worker reverse-complements twice before SAM output (U -> T). */
                mm_bseq1_t scratch = s->seq[off+j];
                scratch.seq = (char*)qseqs[j];
                scratch.qual = NULL;
                mm_revcomp_bseq(&scratch);
                job->sam_sequences[off+j] = scratch.seq;
            } else free((void*)qseqs[j]);
        }
    }
}

static void write_job(shared_job_t *job)
{
    pipeline_t *p = job->pipeline;
    step_t *s = job->step;
    int i, j, k;
    /* Opening one gzip member per job bounds descriptors independently of refs. */
    structured_bam_t *output = structured_bam_append(job->path);
    for (k = 0; k < s->n_frag; ++k) {
        int start = s->seg_off[k], end = start + s->n_seg[k];
        for (i = start; i < end; ++i) {
            mm_bseq1_t output_seq = s->seq[i];
            if (job->batch->sam_sequences[job->sources[i]]) output_seq.seq = job->batch->sam_sequences[job->sources[i]];
            for (j = 0; j < s->n_reg[i]; ++j) {
                const mm_reg1_t *r = &s->reg[i][j];
                assert(!r->sam_pri || r->id == r->parent);
                if ((p->opt->flag & MM_F_NO_PRINT_2ND) && r->id != r->parent) continue;
                /* Same mapped-hit branch and argument order as native map.c. */
                structured_bam_record(output, p->mi, &output_seq, i-start, j, s->n_seg[k],
                              &s->n_reg[start], (const mm_reg1_t*const*)&s->reg[start],
                              p->opt->flag, s->rep_len[i]);
            }
        }
        for (i = start; i < end; ++i) {
            for (j = 0; j < s->n_reg[i]; ++j) free(s->reg[i][j].p);
            free(s->reg[i]);
        }
    }
    structured_bam_close(output);
    free(s->reg);
    free(s->n_reg);
    free(s->seq); /* metadata only: strings belong to the retained shared batch */
    free(s);
    free(job->sources);
    release_batch(job->batch);
}

static void *writer_thread(void *data)
{
    shared_queue_t *queue = data;
    for (;;) {
        shared_job_t *job;
        double started;
        pthread_mutex_lock(&queue->mutex);
        while (!queue->pending && !queue->stop) pthread_cond_wait(&queue->ready, &queue->mutex);
        if (!queue->pending && queue->stop) {
            pthread_mutex_unlock(&queue->mutex);
            break;
        }
        job = queue->pending;
        queue->pending = NULL;
        pthread_cond_signal(&queue->space);
        pthread_mutex_unlock(&queue->mutex);
        started = realtime();
        write_job(job);
        queue->write_seconds += realtime() - started;
        fprintf(stderr, "[shared] batch=%llu reference=%d write_seconds=%.3f\n",
                (unsigned long long)job->number, job->reference, realtime()-started);
        free(job);
    }
    return NULL;
}

int main(int argc, char **argv)
{
    int i, j, n_refs, n_reads, n_writers, map_threads;
    long threads;
    char *end;
    uint64_t batches = 0, records = 0;
    double read_seconds = 0, map_seconds = 0, wait_seconds = 0, write_seconds = 0, index_started;
    double sketch_seconds = 0, route_seconds = 0, route_init_seconds = 0;
    uint64_t route_queries = 0, route_postings = 0, possible_fragments = 0, candidates_total = 0;
    shared_router_t router = {0};
    int *compatible, *seen;
    uint64_t fragments = 0, zero_seed_fragments = 0;
    mm_idxopt_t index_options;
    mm_mapopt_t base_options, *reference_options;
    pipeline_t *pipelines;
    shared_target_t *targets;
    mm_bseq_file_t **reads;
    mm_bseq1_t *seq;
    const char *mates[2];
    pthread_t *writers;
    shared_queue_t *queues;
    if (argc == 2 && strcmp(argv[1], "--version") == 0) {
        puts(TRACS_MM_VERSION);
        return EXIT_SUCCESS;
    }
    if (argc != 5) {
        fprintf(stderr, "Usage: %s THREADS R1 R2 TARGETS_TSV\n", argv[0]);
        return EXIT_FAILURE;
    }
    errno = 0;
    threads = strtol(argv[1], &end, 10);
    if (errno || end == argv[1] || *end || threads < 1 || threads > INT_MAX)
        shared_error("invalid thread count", argv[1]);
    n_writers = threads / 4;
    if (n_writers < 1) n_writers = 1;
    if (n_writers > 4) n_writers = 4;
    map_threads = threads - n_writers;
    if (map_threads < 1) map_threads = 1;
    writers = shared_alloc(n_writers, sizeof(*writers));
    queues = shared_alloc(n_writers, sizeof(*queues));
    for (i = 0; i < n_writers; ++i) {
        if (pthread_mutex_init(&queues[i].mutex, NULL) != 0 ||
            pthread_cond_init(&queues[i].ready, NULL) != 0 ||
            pthread_cond_init(&queues[i].space, NULL) != 0)
            shared_error("cannot initialize writer queue", "pthread");
    }
    mates[0] = argv[2]; mates[1] = argv[3];
    targets = read_targets(argv[4], &n_refs);
    mm_realtime0 = realtime();
    fprintf(stderr, "[shared] source=%s input_passes=1 mapping_threads=%d writer_shards=%d pending_per_writer=1 compression=BGZF:1\n",
            TRACS_MM_VERSION, map_threads, n_writers);
    mm_set_opt(NULL, &index_options, &base_options);
    if (mm_set_opt("sr", &index_options, &base_options) < 0)
        shared_error("no sr preset", TRACS_MM_VERSION);
    base_options.flag |= MM_F_OUT_SAM | MM_F_CIGAR | MM_F_SAM_HIT_ONLY;
    base_options.pri_ratio = 1.0f;
    base_options.best_n = 10;
    if (mm_check_opt(&index_options, &base_options) < 0)
        shared_error("invalid mapping options", "TRACS profile");
    if (base_options.flag & (MM_F_INDEPEND_SEG | MM_F_WEAK_PAIRING))
        shared_error("unsupported shared sketch segmentation", "TRACS profile");
    shared_thread_zero = shared_alloc(map_threads, sizeof(*shared_thread_zero));
    pipelines = shared_alloc(n_refs, sizeof(*pipelines));
    reference_options = shared_alloc(n_refs, sizeof(*reference_options));
    index_started = realtime();
    for (i = 0; i < n_refs; ++i) {
        double started = realtime();
        mm_idx_reader_t *reader = mm_idx_reader_open(targets[i].reference, &index_options, NULL);
        mm_idx_t *index;
        if (!reader) shared_error("cannot open reference", targets[i].reference);
        index = mm_idx_reader_read(reader, (int)threads);
        if (!index || (index->flag & MM_I_NO_SEQ) || !mm_idx_reader_eof(reader))
            shared_error("expected one sequence-bearing index", targets[i].reference);
        mm_idx_reader_close(reader);
        reference_options[i] = base_options;
        mm_mapopt_update(&reference_options[i], index);
        pipelines[i].mi = index;
        pipelines[i].opt = &reference_options[i];
        pipelines[i].n_threads = map_threads;
        pipelines[i].n_fp = 2;
        pipelines[i].mini_batch_size = base_options.mini_batch_size;
        structured_bam_header(index, targets[i].sam, argc, argv);
        fprintf(stderr, "[shared] reference=%d index_seconds=%.3f\n", i+1, realtime()-started);
    }
    fprintf(stderr, "[shared] index_total_seconds=%.3f\n", realtime()-index_started);
    index_started = realtime();
    router.keys = kh_init(shared_route);
    compatible = shared_alloc(n_refs, sizeof(*compatible));
    seen = shared_alloc(n_refs, sizeof(*seen));
    for (i = 0; i < n_refs; ++i) {
        compatible[i] = shared_sketch_compatible(&pipelines[0], &pipelines[i]);
        if (compatible[i]) {
            router.reference = i;
            mm_idx_foreach_key(pipelines[i].mi, shared_add_key, &router);
        }
    }
    route_init_seconds = realtime() - index_started;
    fprintf(stderr, "[shared] route_init_seconds=%.3f route_keys=%llu route_postings=%llu\n",
            route_init_seconds, (unsigned long long)kh_size(router.keys), (unsigned long long)router.n);
    reads = open_bseqs(2, mates);
    if (!reads) shared_error("cannot open paired reads", mates[0]);
    for (i = 0; i < n_writers; ++i)
        if (pthread_create(&writers[i], NULL, writer_thread, &queues[i]) != 0)
            shared_error("cannot start writer thread", "pthread_create");
    for (;;) {
        double started = realtime();
        shared_batch_t *batch;
        seq = mm_bseq_read_frag2(2, reads, base_options.mini_batch_size, 1, 0, &n_reads);
        read_seconds += realtime()-started;
        if (!seq) break;
        ++batches; records += (uint64_t)n_reads;
        fprintf(stderr, "[shared] input_progress batches=%llu records_total=%llu\n",
                (unsigned long long)batches, (unsigned long long)records);
        if (n_reads % 2) shared_error("odd paired batch size", mates[0]);
        for (j = 0; j < n_reads; j += 2) {
            if (!mm_qname_same(seq[j].name, seq[j+1].name))
                shared_error("paired FASTQ names differ", seq[j].name);
            if (!seq[j].qual || !seq[j+1].qual)
                shared_error("expected FASTQ quality fields", seq[j].name);
        }
        batch = shared_alloc(1, sizeof(*batch));
        batch->seq = seq; batch->n_seq = n_reads; batch->users = 1;
        batch->sam_sequences = shared_alloc(n_reads, sizeof(*batch->sam_sequences));
        {
        step_t original = {0};
        shared_candidates_t *candidates = shared_alloc(n_refs, sizeof(*candidates));
        shared_sketch_t sketch;
        int f;
        original.seq = shared_alloc(n_reads, sizeof(*seq));
        memcpy(original.seq, seq, n_reads * sizeof(*seq));
        original.n_seq = n_reads;
        prepare_shared_step(&pipelines[0], &original, 1);
        batch->n_frag = original.n_frag;
        batch->minimizers = shared_alloc(original.n_frag, sizeof(*batch->minimizers));
        sketch.step = &original;
        sketch.minimizers = batch->minimizers;
        sketch.sam_sequences = batch->sam_sequences;
        started = realtime();
        kt_for(map_threads, sketch_shared_fragment, &sketch, original.n_frag);
        sketch_seconds += realtime() - started;
        started = realtime();
        memset(seen, 0, n_refs * sizeof(*seen));
        for (f = 0; f < original.n_frag; ++f) {
            size_t key;
            for (key = 0; key < batch->minimizers[f].n; ++key) {
                khint_t hit = kh_get(shared_route, router.keys, batch->minimizers[f].a[key].x >> 8);
                ++route_queries;
                if (hit != kh_end(router.keys)) {
                    size_t posting;
                    for (posting = kh_val(router.keys, hit); posting != SIZE_MAX; posting = router.postings[posting].next) {
                        int ref = router.postings[posting].reference;
                        ++route_postings;
                        if (seen[ref] != f + 1) {
                            seen[ref] = f + 1;
                            shared_candidate_push(&candidates[ref], f);
                        }
                    }
                }
            }
        }
        /* Incompatible sketch parameters use native sketching and mapping. */
        for (i = 0; i < n_refs; ++i)
            if (!compatible[i])
                for (f = 0; f < original.n_frag; ++f) shared_candidate_push(&candidates[i], f);
        route_seconds += realtime() - started;
        possible_fragments += (uint64_t)original.n_frag * n_refs;
        for (i = 0; i < n_refs; ++i) {
            shared_queue_t *queue = &queues[i % n_writers];
            step_t *step;
            shared_job_t *job;
            mm128_v *compact_minimizers;
            candidates_total += candidates[i].n;
            if (!candidates[i].n) { free(candidates[i].a); continue; }
            job = shared_alloc(1, sizeof(*job));
            step = shared_compact_step(&pipelines[i], &original, &candidates[i], &job->sources);
            compact_minimizers = shared_alloc(step->n_frag, sizeof(*compact_minimizers));
            for (f = 0; f < step->n_frag; ++f)
                compact_minimizers[f] = batch->minimizers[candidates[i].a[f]];
            free(candidates[i].a);
            shared_batch_minimizers = compatible[i] ? compact_minimizers : NULL;
            memset(shared_thread_zero, 0, map_threads * sizeof(*shared_thread_zero));
            started = realtime();
            worker_pipeline(&pipelines[i], 1, step);
            map_seconds += realtime()-started;
            shared_batch_minimizers = NULL;
            free(compact_minimizers);
            fragments += step->n_frag;
            for (j = 0; j < map_threads; ++j) zero_seed_fragments += shared_thread_zero[j];
            fprintf(stderr, "[shared] batch=%llu reference=%d records=%d map_seconds=%.3f\n",
                    (unsigned long long)batches, i+1, step->n_seq, realtime()-started);
            /* Destroy map scratch before queueing; only alignments await output. */
            for (j = 0; j < map_threads; ++j) mm_tbuf_destroy(step->buf[j]);
            free(step->buf); step->buf = NULL;
            job->pipeline = &pipelines[i]; job->step = step; job->batch = batch;
            job->path = targets[i].sam; job->number = batches; job->reference = i+1;
            __sync_add_and_fetch(&batch->users, 1);
            started = realtime();
            pthread_mutex_lock(&queue->mutex);
            while (queue->pending) pthread_cond_wait(&queue->space, &queue->mutex);
            queue->pending = job;
            pthread_cond_signal(&queue->ready);
            pthread_mutex_unlock(&queue->mutex);
            wait_seconds += realtime()-started;
        }
        for (j = 0; j < map_threads; ++j) mm_tbuf_destroy(original.buf[j]);
        free(original.buf); free(original.reg); free(original.n_reg); free(original.seq);
        free(candidates);
        }
        release_batch(batch);
    }
    for (i = 0; i < n_writers; ++i) {
        pthread_mutex_lock(&queues[i].mutex);
        queues[i].stop = 1;
        pthread_cond_signal(&queues[i].ready);
        pthread_mutex_unlock(&queues[i].mutex);
    }
    for (i = 0; i < n_writers; ++i) {
        if (pthread_join(writers[i], NULL) != 0) shared_error("cannot join writer", "pthread_join");
        write_seconds += queues[i].write_seconds;
        pthread_mutex_destroy(&queues[i].mutex);
        pthread_cond_destroy(&queues[i].ready);
        pthread_cond_destroy(&queues[i].space);
    }
    free(writers); free(queues);
    mm_bseq_close(reads[0]); mm_bseq_close(reads[1]); free(reads);
    for (i = 0; i < n_refs; ++i) {
        structured_bam_finish(targets[i].sam);
        free(pipelines[i].str.s);
        mm_idx_destroy((mm_idx_t*)pipelines[i].mi);
        free(targets[i].reference); free(targets[i].sam);
    }
    free(targets); free(pipelines); free(reference_options);
    free(shared_thread_zero);
    free(compatible); free(seen); free(router.postings); kh_destroy(shared_route, router.keys);
    fprintf(stderr, "[shared] route_init_seconds=%.3f route_seconds=%.3f route_queries=%llu route_postings_visited=%llu candidate_combinations=%llu possible_combinations=%llu candidate_rate=%.9f\n",
            route_init_seconds, route_seconds, (unsigned long long)route_queries, (unsigned long long)route_postings,
            (unsigned long long)candidates_total, (unsigned long long)possible_fragments,
            possible_fragments ? (double)candidates_total / possible_fragments : 0.0);
    fprintf(stderr, "[shared] input_passes=1 batches=%llu records=%llu references=%d read_seconds=%.3f map_seconds=%.3f writer_elapsed_sum_seconds=%.3f queue_wait_seconds=%.3f wall_seconds=%.3f\n",
            (unsigned long long)batches, (unsigned long long)records, n_refs,
            read_seconds, map_seconds, write_seconds, wait_seconds, realtime()-mm_realtime0);
    fprintf(stderr, "[shared] sketch_seconds=%.3f mapped_fragments=%llu zero_seed_fragments=%llu\n",
            sketch_seconds, (unsigned long long)fragments, (unsigned long long)zero_seed_fragments);
    return records ? EXIT_SUCCESS : EXIT_FAILURE;
}
