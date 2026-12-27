"""Build a private minimap2 translation unit; the baseline executable is untouched."""
import os
from pathlib import Path
import re
import shlex
import subprocess
import tarfile
from urllib.request import ProxyHandler, build_opener


def replace_once(text, old, new):
    if text.count(old) != 1:
        raise RuntimeError(f"Unsupported minimap2 source around {old[:80]!r}")
    return text.replace(old, new, 1)


def checked_index(text):
    """Keep prebuilt indexes usable, but never accept a short field as EOF."""
    # is_idx holds a file size before assignment to the reader's Boolean flag.
    text = replace_once(text, "r->is_idx = is_idx;", "r->is_idx = is_idx != 0;")
    prefix, body = text.split("mm_idx_t *mm_idx_load(FILE *fp)", 1)
    body, suffix = body.split("int64_t mm_idx_is_idx(", 1)
    # The first two reads (magic, header) already check their full lengths.
    fields = [("&l", 1, "1"), ("s->name", 1, "l"), ("&s->len", 4, "1"),
              ("&b->n", 4, "1"), ("b->p", 8, "b->n"), ("&size", 4, "1"),
              ("x", 8, "2"), ("mi->S", 4, "(sum_len + 7) / 8")]
    for dest, width, count in fields:
        read = f"fread({dest}, {width}, {count}, fp)"
        guard = f"{read} != (size_t)({count})"
        if dest in ("s->name", "b->p", "mi->S"):
            guard = f"({count}) && (!{dest} || {guard})"
        if dest == "&b->n":
            guard += " || b->n < 0"
        body = replace_once(body, read + ";", f"if ({guard}) goto incomplete;")
    body = replace_once(body, "\treturn mi;\n}", "\treturn mi;\nincomplete:\n"
                        "\tmm_idx_destroy(mi);\n\treturn NULL;\n}")
    return prefix + "mm_idx_t *mm_idx_load(FILE *fp)" + body + "int64_t mm_idx_is_idx(" + suffix


def checked_kthread(text):
    # Link these checked implementations into the private executable only.
    # index.c also calls these symbols, so keep the upstream void signatures.
    text = replace_once(text,
        "\t\tfor (i = 0; i < n_threads; ++i) pthread_create(&tid[i], 0, ktf_worker, &t.w[i]);\n"
        "\t\tfor (i = 0; i < n_threads; ++i) pthread_join(tid[i], 0);",
        "\t\tshared_launch(tid, n_threads, ktf_worker, t.w, sizeof(*t.w), NULL, NULL);")
    text = replace_once(text,
        "\tfor (i = 0; i < n_threads; ++i) pthread_create(&tid[i], 0, ktp_worker, &aux.workers[i]);\n"
        "\tfor (i = 0; i < n_threads; ++i) pthread_join(tid[i], 0);",
        "\tshared_launch(tid, n_threads, ktp_worker, aux.workers, sizeof(*aux.workers), &aux.mutex, &aux.n_workers);")
    text = replace_once(text, "\t\t// test whether we can kick off the job with this worker\n\t\tpthread_mutex_lock(&p->mutex);",
        "\t\tpthread_mutex_lock(&p->mutex);\n"
        "\t\tif (!p->n_workers) { pthread_mutex_unlock(&p->mutex); return NULL; }")
    text = replace_once(text,
        "\tpthread_mutex_init(&aux.mutex, 0);\n\tpthread_cond_init(&aux.cv, 0);",
        '\tif (pthread_mutex_init(&aux.mutex, 0) || pthread_cond_init(&aux.cv, 0)) {\n'
        '\t\tshared_worker_error("cannot initialize pipeline", "pthread"); return;\n\t}')
    for name in ("ktf_worker_t", "ktp_worker_t"):
        text = replace_once(text, f"calloc(n_threads, sizeof({name}));", f"shared_alloc(n_threads, sizeof({name}));")
    text = replace_once(text,
        "\t\tif (min > t->w[i].i) min = t->w[i].i, min_i = i;",
        "\t\tif (min > (k = __atomic_load_n(&t->w[i].i, __ATOMIC_RELAXED))) min = k, min_i = i;")
    return text


def build_shared(baseline_version, build_dir, threads, source_archive=None):
    match = re.fullmatch(r"(\d+\.\d+(?:\.\d+)?)(?:-r\d+)?", baseline_version)
    if match is None:
        raise ValueError(f"Cannot identify minimap2 release: {baseline_version!r}")
    release = match.group(1)
    build_dir = Path(build_dir).resolve()
    build_dir.mkdir()
    vendor = Path(__file__).with_name("vendor")
    bundled = vendor / f"minimap2-v{release}.tar.gz"
    if source_archive is None and bundled.is_file():
        source_archive = bundled
    if source_archive is None:
        # This source-only fallback is direct and strictly bounded to 16 MB.
        url = f"https://codeload.github.com/lh3/minimap2/tar.gz/refs/tags/v{release}"
        opener = build_opener(ProxyHandler({}))
        with opener.open(url, timeout=30) as stream:
            data = stream.read(16_000_000)
        if len(data) >= 16_000_000:
            raise RuntimeError("Source download reached its 16 MB limit")
        source_archive = build_dir / f"minimap2-v{release}.tar.gz"
        source_archive.write_bytes(data)
    with tarfile.open(source_archive) as archive:
        archive.extractall(build_dir, filter="data")
    with tarfile.open(vendor / "zlib-1.4.tar.gz") as archive:
        archive.extractall(build_dir, filter="data")
    source = build_dir / f"minimap2-{release}"
    zlib_source = build_dir / "zlib-1.4"
    zlib_library = zlib_source / "libz.a"
    # Reject silent partial input in the native paired reader. This edits only
    # the extracted private library, and retains its one-pass kseq parser.
    bseq = (source / "bseq.c").read_text()
    bseq = replace_once(bseq,
        "\t\tfor (i = 0; i < n_fp; ++i)\n\t\t\tif (kseq_read(fp[i]->ks) >= 0)\n\t\t\t\t++n_read;",
        "\t\tfor (i = 0; i < n_fp; ++i) {\n"
        "\t\t\tint status = kseq_read(fp[i]->ks), zstatus;\n"
        "\t\t\tif (status < -1) { fprintf(stderr, \"[shared] ERROR malformed FASTQ\\n\"); exit(EXIT_FAILURE); }\n"
        "\t\t\t(void)gzerror(fp[i]->fp, &zstatus);\n"
        "\t\t\tif (zstatus != Z_OK && zstatus != Z_STREAM_END) { fprintf(stderr, \"[shared] ERROR compressed FASTQ read\\n\"); exit(EXIT_FAILURE); }\n"
        "\t\t\tif (status >= 0) ++n_read;\n\t\t}")
    bseq = replace_once(bseq, "\t\t\tif (n_read > 0)\n",
        "\t\t\tif (n_read > 0) { fprintf(stderr, \"[shared] ERROR paired FASTQ counts differ\\n\"); exit(EXIT_FAILURE); }\n"
        "\t\t\tif (n_read > 0)\n")
    (source / "bseq.c").write_text(bseq)
    index_source = source / "index.c"
    index_text = checked_index(index_source.read_text())
    index_source.write_text(index_text + r"""
/* Enumerate exactly the keys accepted by mm_idx_get, including frequent keys. */
void mm_idx_foreach_key(const mm_idx_t *mi, void (*visit)(uint64_t, void*), void *data)
{
    uint32_t bucket;
    for (bucket = 0; bucket < 1U << mi->b; ++bucket) {
        idxhash_t *h = (idxhash_t*)mi->B[bucket].h;
        khint_t k;
        if (!h) continue;
        for (k = 0; k < kh_end(h); ++k)
            if (kh_exist(h, k)) visit(((kh_key(h, k) >> 1) << mi->b) | bucket, data);
    }
}
""")
    cc = shlex.split(os.environ.get("CC", "cc"))
    make = ["make", f"-j{min(threads, 8)}"]
    subprocess.run(["sh", "./configure", "--static"], cwd=zlib_source, check=True,
                   env={**os.environ, "CC": shlex.join(cc)})
    subprocess.run([*make, "libz.a"], cwd=zlib_source, check=True)
    subprocess.run([*make, f"CC={shlex.join(cc)}",
                    f"CPPFLAGS=-DHAVE_KALLOC -I{shlex.quote(str(zlib_source))}",
                    f"LIBS=-lm {shlex.quote(str(zlib_library))} -lpthread"],
                   cwd=source, check=True)
    version = subprocess.check_output([source / "minimap2", "--version"], text=True).strip()
    if version != baseline_version:
        raise RuntimeError(f"Source version {version} differs from baseline {baseline_version}")

    shared_source = build_dir / "minimap2_shared.c"
    shared_source.write_text(shared_translation_unit(source))
    # Match the active SAM->BAM converter's uracil policy (modern: T; old: N).
    probe_sam = b"@HD\tVN:1.6\n@SQ\tSN:probe\tLN:10\nprobe\t0\tprobe\t1\t60\t2M\t*\t0\t0\tUu\tII\n"
    probe_bam = subprocess.check_output(["samtools", "view", "-b", "-"], input=probe_sam)
    probe_sequence = subprocess.check_output(["samtools", "view", "-"], input=probe_bam).split(b"\t")[9]
    if probe_sequence not in (b"TT", b"NN"):
        raise RuntimeError(f"Unsupported SAM-to-BAM uracil policy: {probe_sequence!r}")
    bam_u_code = 8 if probe_sequence == b"TT" else 15
    (build_dir / "samtools-transport.txt").write_text(
        subprocess.check_output(["samtools", "--version"]).decode("utf-8", errors="replace") + f"uracil_code={bam_u_code}\n")
    binary = build_dir / "minimap2-tracs-shared"
    subprocess.run(cc + ["-O2", "-Wall", "-DHAVE_KALLOC", f"-DTRACS_BAM_U_CODE={bam_u_code}", f'-DTRACS_MM_VERSION="{version}"',
                         "-I", source, "-I", zlib_source, shared_source, source / "libminimap2.a",
                         "-o", binary, "-lm", zlib_library, "-lpthread"], check=True)
    (build_dir / "source-version.txt").write_text(f"baseline={baseline_version}\ncompiled={version}\n")
    return binary


def shared_translation_unit(source):
    mapping = (source / "map.c").read_text()
    # Capture the native index lookup's empty result without a second lookup.
    # Keep all frequency filtering and re-seeding in the upstream function.
    matches = (source / "seed.c").read_text().split("mm_seed_t *mm_collect_matches(", 1)[1]
    matches = "static mm_seed_t *shared_collect_matches(" + matches
    matches = replace_once(matches,
        "\tm = mm_seed_collect_all(km, mi, mv, &n_m0);",
        "\tm = mm_seed_collect_all(km, mi, mv, &n_m0);\n"
        "\tshared_zero_index_seeds = n_m0 == 0;")
    declarations = ("static void shared_worker_error(const char*, const char*);\n"
                    "static const mm128_v *shared_batch_minimizers;\n"
                    "static uint64_t *shared_thread_zero;\n"
                    "static __thread const mm128_v *shared_query_minimizers;\n"
                    "static __thread uint64_t *shared_zero_counter;\n"
                    "static __thread int shared_zero_index_seeds;\n"
                    "mm_seed_t *mm_seed_collect_all(void*, const mm_idx_t*, const mm128_v*, int32_t*);\n"
                    "void mm_seed_select(int32_t, mm_seed_t*, int, int, int, int);\n\n")
    mapping = replace_once(mapping, "static mm128_t *collect_seed_hits_heap(",
                           declarations + matches + "\nstatic mm128_t *collect_seed_hits_heap(")
    if mapping.count("m = mm_collect_matches(") != 2:
        raise RuntimeError("Unsupported minimap2 seed collection")
    mapping = mapping.replace("m = mm_collect_matches(", "m = shared_collect_matches(")
    mapping = replace_once(mapping,
        "\tcollect_minimizers(b->km, opt, mi, n_segs, qlens, seqs, &mv);",
        "\tif (shared_query_minimizers) {\n"
        "\t\tmv.n = mv.m = shared_query_minimizers->n;\n"
        "\t\tmv.a = (mm128_t*)kmalloc(b->km, mv.n * sizeof(mm128_t));\n"
        "\t\tif (mv.n) memcpy(mv.a, shared_query_minimizers->a, mv.n * sizeof(mm128_t));\n"
        "\t} else collect_minimizers(b->km, opt, mi, n_segs, qlens, seqs, &mv);")
    mapping = replace_once(mapping,
        "\tchn_pen_gap  = opt->chain_gap_scale * 0.01 * mi->k;",
        "\t/* No indexed seeds: no chain, frequency rescue, alignment or pair can exist. */\n"
        "\tif (shared_zero_index_seeds) {\n"
        "\t\tb->frag_gap = max_chain_gap_ref;\n"
        "\t\tb->rep_len = 0;\n"
        "\t\tif (shared_zero_counter) ++*shared_zero_counter;\n"
        "\t\tkfree(b->km, mv.a);\n"
        "\t\tkfree(b->km, a);\n"
        "\t\tkfree(b->km, mini_pos);\n"
        "\t\treturn;\n"
        "\t}\n\n"
        "\tchn_pen_gap  = opt->chain_gap_scale * 0.01 * mi->k;")
    mapping = replace_once(mapping,
        "\tmm_tbuf_t *b = s->buf[tid];",
        "\tmm_tbuf_t *b = s->buf[tid];\n"
        "\tshared_query_minimizers = shared_batch_minimizers ? &shared_batch_minimizers[i] : NULL;\n"
        "\tshared_zero_counter = shared_thread_zero ? &shared_thread_zero[tid] : NULL;")
    before, after = mapping.split("static void *worker_pipeline(", 1)
    start = after.index("\t\t\ts->p = p;\n")
    end = after.index("\t\t\treturn s;", start)
    setup = after[start:end]
    if "mm_qname_same" not in setup or "s->buf" not in setup:
        raise RuntimeError("Unsupported minimap2 batch setup")
    # The caller validates exactly two entries per pair before this step.
    setup = replace_once(setup, "!mm_qname_same(s->seq[i-1].name, s->seq[i].name)", "i % 2 == 0")
    setup = ("static void prepare_shared_step(pipeline_t *p, step_t *s, int frag_mode)\n"
             "{\n\tint i, j;\n" +
             "".join(line.removeprefix("\t\t") for line in setup.splitlines(keepends=True)) +
             "}\n\n")
    # Only the worker's temporary reverse complement changes. Borrowed source
    # fields stay immutable while another reference's SAM writer uses them.
    old = ("\t\tif (s->n_seg[i] == 2 && ((j == 0 && (pe_ori>>1&1)) || (j == 1 && (pe_ori&1))))\n"
           "\t\t\tmm_revcomp_bseq(&s->seq[off + j]);\n"
           "\t\tqlens[j] = s->seq[off + j].l_seq;\n"
           "\t\tqseqs[j] = s->seq[off + j].seq;")
    new = ("\t\tqlens[j] = s->seq[off + j].l_seq;\n"
           "\t\tqseqs[j] = s->seq[off + j].seq;\n"
           "\t\tif (s->n_seg[i] == 2 && ((j == 0 && (pe_ori>>1&1)) || (j == 1 && (pe_ori&1)))) {\n"
           "\t\t\tmm_bseq1_t scratch = s->seq[off + j];\n"
           "\t\t\tscratch.seq = strdup(scratch.seq);\n"
           "\t\t\tscratch.qual = NULL;\n"
           '\t\t\tif (!scratch.seq) { shared_worker_error("scratch allocation", "mapping"); return; }\n'
           "\t\t\tmm_revcomp_bseq(&scratch);\n"
           "\t\t\tqseqs[j] = scratch.seq;\n\t\t}")
    before = replace_once(before, old, new)
    before = replace_once(before, "\t\t\tmm_revcomp_bseq(&s->seq[off + j]);",
                          "\t\t\tfree((void*)qseqs[j]);")
    extension = Path(__file__).with_name("shared_paired.c").read_text()
    extension = replace_once(extension, '#include "kthread.c"', checked_kthread((source / "kthread.c").read_text()))
    extension = extension.replace('#include "routing.c"', Path(__file__).with_name("routing.c").read_text())
    bam_header = Path(__file__).with_name("structured_bam.h")
    if bam_header.is_file():
        extension = extension.replace('#include "structured_bam.h"', bam_header.read_text())
    return before + setup + "static void *worker_pipeline(" + after + "\n" + extension
