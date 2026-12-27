"""Shared paired-read mapping, followed by unmodified TRACS per-reference analysis."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
import fcntl
import gzip
import hashlib
import importlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import time
from zipfile import ZipFile

from build_shared import build_shared
from reference_selection import select_references, write_selection
from post_profile import PostProfile
from counts_io import CountsCapture, verified_align, create_memfd
from build_counts import build_counts


def identifier(value):
    if not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", value):
        raise ValueError(f"Unsupported sample or reference ID: {value!r}")
    return value


def sha256(path):
    result = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            result.update(chunk)
    return result.hexdigest()


def saved_candidates(candidates, hits):
    refs = list(dict.fromkeys(line.strip() for line in candidates.read_text().splitlines() if line.strip()))
    with hits.open(newline="") as handle:
        hit_refs = {row["name"] for row in csv.DictReader(handle)}
    if set(refs) - hit_refs:
        raise ValueError(f"Candidates absent from Sourmash hits: {sorted(set(refs) - hit_refs)}")
    return refs


def pileup_from_sam(sam, reference, outdir, prefix, threads, Q, q, l, V, T, max_div,
                    profile, mode, counts_tool=None, counts_fd=None, both_strands=True):
    # view's uncompressed BAM stream is compressed only once, by coordinate sort.
    with tempfile.TemporaryDirectory(prefix="sort-", dir=outdir) as sort_dir:
        bam_path = Path(sort_dir) / "sorted.bam"
        with profile.interval("sort_view"), subprocess.Popen([
            "samtools", "view", "-u",
            "--input-fmt-option", f"filter=[de] < {max_div}", str(sam),
        ], stdout=subprocess.PIPE) as view:
            try:
                subprocess.run([
                    "samtools", "sort", "--threads", str(max(0, threads - 2)),
                    *(["-l", "1"] if mode == "fast" else []),
                    "-T", str(Path(sort_dir) / "sort"), "-o", str(bam_path), "-",
                ], stdin=view.stdout, check=True)
            finally:
                view.stdout.close()
            if view.wait():
                raise subprocess.CalledProcessError(view.returncode, view.args)
        profile.data["sorted_bam_bytes"] = bam_path.stat().st_size
        env = dict(os.environ)
        env.pop("TRACS_COUNTS_PREFIX", None)
        env.pop("TRACS_COUNTS_FD", None)
        if counts_fd is not None:
            env["TRACS_COUNTS_FD"] = str(counts_fd)
            env["TRACS_COUNTS_BOTH_STRANDS"] = "1" if both_strands else "0"
        with profile.interval("pileup"), open(prefix + "_pileup.txt.gz", "xb") as archive:
            with subprocess.Popen([
                str(counts_tool or "htsbox"), "pileup", "-C", "-s", "0", "-f", str(reference),
                "-Q", str(Q), "-q", str(q), "-l", str(l), "-S", "0",
                "-V", str(V), "-T", str(T), str(bam_path),
            ], stdout=subprocess.PIPE, env=env,
                pass_fds=(counts_fd,) if counts_fd is not None else ()) as pileup:
                try:
                    subprocess.run(["gzip", *(["-1"] if mode == "fast" else []), "-c"],
                                   stdin=pileup.stdout, stdout=archive, check=True)
                finally:
                    pileup.stdout.close()
                if pileup.wait():
                    raise subprocess.CalledProcessError(pileup.returncode, pileup.args)



def reference_worker(args):
    profile = PostProfile(args.reference, args.postprocess_mode)
    status = "failed"
    try:
        reference_worker_profiled(args, profile)
        status = "complete"
    finally:
        profile.finish(args.profile_output, args.output, status)


def reference_worker_profiled(args, profile):
    # Set before importing native TRACS/numpy. Each worker owns one reference.
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        os.environ[key] = "1"
    with profile.interval("import"):
        module = importlib.import_module("tracs.align")
    original = module.align_and_pileup
    native_gzip = module.gzip
    native_prior = module.find_dirichlet_priors
    native_posterior = module.calculate_posteriors
    calls = []
    counts_fd = None
    counts_arrays = []

    def replay(reference, outdir, prefix, r1, r2=None, *, Q, q, l, V, T,
               max_div, n_cpu, **kwargs):
        nonlocal counts_fd
        if calls or Path(reference) != args.reference:
            raise RuntimeError(f"Unexpected native pileup reference: {reference}")
        if args.counts_mode == "structured":
            counts_fd = create_memfd()
        pileup_from_sam(args.sam, reference, outdir, prefix, n_cpu, Q, q, l, V, T, max_div,
                        profile, args.postprocess_mode,
                        args.counts_tool if args.counts_mode == "structured" else None,
                        counts_fd,
                        native_args.require_both_strands)
        calls.append(reference)

    argv = ["-i", str(args.r1), str(args.r2), "--refseqs", str(args.reference),
            "--prefix", args.sample, "-o", str(args.output), "-t", str(args.threads)]
    if args.keep_all:
        argv.append("--keep-all")
    native_args = module.align_parser(argparse.ArgumentParser()).parse_args(argv)
    module.align_and_pileup = replay
    module.gzip = profile.gzip_proxy(native_gzip, args.postprocess_mode)
    module.find_dirichlet_priors = profile.timed(native_prior, "prior_fit")
    module.calculate_posteriors = profile.timed(native_posterior, "posterior_estimate")
    capture = CountsCapture(args.profile_output.with_name(args.reference.stem + ".counts.json"), args.save_raw_counts)
    def load_counts(ref, parsed):
        import numpy as np
        with profile.interval("counts_array_load"):
            if counts_fd is None:
                raise RuntimeError("Counts memfd was not created")
            array = np.load(f"/proc/self/fd/{counts_fd}", mmap_mode="r+", allow_pickle=False)
            counts_arrays.append(array)
            expected = sum(len(seq) for name, seq in module.fx.Fasta(str(args.reference), build_index=False))
            if array.dtype != np.dtype("<f8") or array.shape != (expected, 4):
                raise RuntimeError("Structured counts dtype/shape mismatch")
            return array
    native_align = verified_align(module, loader=load_counts if args.counts_mode == "structured" else None, capture=capture)
    native_start = time.monotonic()
    try:
        native_align(native_args)
    finally:
        native_end = time.monotonic()
        module.align_and_pileup = original
        module.gzip = native_gzip
        module.find_dirichlet_priors = native_prior
        module.calculate_posteriors = native_posterior
        try:
            for array in counts_arrays:
                array._mmap.close()
        finally:
            if counts_fd is not None:
                os.close(counts_fd)
        profile.native_remainder(native_start, native_end)
    if len(calls) != 1:
        raise RuntimeError("Native TRACS did not process the reference exactly once")
    expected = args.output / f"{args.sample}_ref_{args.reference.stem}_pileup.txt.gz"
    if not expected.is_file():
        raise RuntimeError(f"Native pileup missing: {expected}")


def provenance(args, version):
    files = {}
    for key in ("r1", "r2", "database", "candidates", "hits", "mapper"):
        path = getattr(args, key)
        if path is not None:
            stat = path.stat()
            files[key] = {"path": str(path), "bytes": stat.st_size, "mtime_ns": stat.st_mtime_ns}
            if key in ("candidates", "hits", "mapper"):
                files[key]["sha256"] = sha256(path)
    import importlib.metadata
    import importlib.util
    package = importlib.metadata.distribution("tracs")
    native = {}
    for location in importlib.util.find_spec("tracs").submodule_search_locations:
        for source in sorted(Path(location).glob("*.py")):
            native["tracs/" + source.name] = sha256(source)
    extension = Path(importlib.util.find_spec("TRACS").origin)
    native[extension.name] = sha256(extension)
    tools = {name: sha256(shutil.which(name)) for name in ("samtools", "htsbox")}
    return {"format": 3, "sample": args.sample, "inputs": files,
            "minimap2": version, "tracs_version": package.version, "native_sources": native,
            "tools": tools,
            "wrapper_sha256": sha256(__file__), "keep_all": args.keep_all,
            "reference_selection_sha256": sha256(Path(__file__).with_name("reference_selection.py")),
            "refs": args.refs, "max_references": args.max_references,
            "threads": args.threads, "reference_jobs": args.reference_jobs,
            "keep_sam": args.keep_sam, "postprocess_mode": args.postprocess_mode,
            "post_profile_sha256": sha256(Path(__file__).with_name("post_profile.py")),
            "counts_mode": args.counts_mode, "counts_tool": str(args.counts_tool),
            "counts_transport": "anonymous_memfd" if args.counts_mode == "structured" else "pileup_text",
            "counts_tool_sha256": sha256(args.counts_tool) if args.counts_tool else None,
            "save_raw_counts": args.save_raw_counts,
            "counts_io_sha256": sha256(Path(__file__).with_name("counts_io.py"))}


def log_stage(attempt, text):
    line = f"{time.strftime('%Y-%m-%d %H:%M:%S')} {text}"
    print(line, flush=True)
    with (attempt / "progress.log").open("a") as handle:
        handle.write(line + "\n")


def process_reference(args, attempt, ref, threads):
    output = attempt / "reference_work" / ref
    output.mkdir()
    sam = attempt / "sam" / (ref + ".bam")
    cmd = [sys.executable, str(Path(__file__).resolve()), "_reference",
           "--r1", str(args.r1), "--r2", str(args.r2), "--sample", args.sample,
           "--reference", str(attempt / "references" / (ref + ".fasta")),
           "--sam", str(sam), "--output", str(output), "--threads", str(threads),
           "--postprocess-mode", args.postprocess_mode,
           "--counts-mode", args.counts_mode,
           *(["--counts-tool", str(args.counts_tool)] if args.counts_tool else []),
           *(["--save-raw-counts"] if args.save_raw_counts else []),
           "--profile-output", str(attempt / "logs" / (ref + ".post.json"))]
    if args.keep_all:
        cmd.append("--keep-all")
    env = {**os.environ, "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1",
           "MKL_NUM_THREADS": "1", "NUMEXPR_NUM_THREADS": "1"}
    with (attempt / "logs" / (ref + ".log")).open("wb") as log:
        subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, env=env, check=True)
    files = []
    for source in sorted(output.iterdir()):
        if not source.is_file() or not source.name.startswith(args.sample + "_"):
            raise RuntimeError(f"Unexpected worker output: {source}")
        destination = attempt / source.name
        if destination.exists():
            raise FileExistsError(destination)
        source.rename(destination)
        files.append({"name": destination.name, "bytes": destination.stat().st_size})
    output.rmdir()
    if not args.keep_sam:
        sam.unlink()
    reference = attempt / "references" / (ref + ".fasta")
    reference.unlink()
    reference.with_suffix(".fasta.fai").unlink(missing_ok=True)
    return ref, files


def run_alignment(args, attempt):
    for directory in ("references", "sam", "reference_work", "logs"):
        (attempt / directory).mkdir()
    log_stage(attempt, f"{args.sample}: screening")
    with ZipFile(args.database) as archive:
        members = set(archive.namelist())
        if "sourmashDB.sbt.zip" not in members:
            raise ValueError("Database must contain sourmashDB.sbt.zip and <reference>.fasta.gz")
        hits = attempt / (args.sample + "_sourmash_hits.csv")
        if args.hits is not None:
            refs = saved_candidates(args.candidates, args.hits)
            shutil.copyfile(args.hits, hits)
        else:
            # Native screening shells out internally; reject unsafe paths before invocation.
            from tracs.utils import run_gather
            screen = attempt / "screen"
            screen.mkdir()
            smdb = screen / "sourmashDB.sbt.zip"
            with archive.open("sourmashDB.sbt.zip") as source, smdb.open("xb") as target:
                shutil.copyfileobj(source, target)
            paths = [args.r1, args.r2, smdb, attempt, screen]
            if any(not re.fullmatch(r"[A-Za-z0-9_./-]+", str(path)) for path in paths):
                raise ValueError("Native screening requires paths without spaces or shell characters")
            refs = run_gather(input_files=[str(args.r1), str(args.r2)], databasefile=str(smdb),
                              output=str(hits)[:-4], temp_dir=str(screen) + "/")
            smdb.unlink()
            (screen / "query.sig").unlink()
            screen.rmdir()
        refs = list(dict.fromkeys(refs))
        refs, selection = select_references(refs, hits, args.refs, args.max_references)
        write_selection(attempt, selection)
        saved_provenance = json.loads((attempt / "provenance.json").read_text())
        saved_provenance["reference_selection"] = selection
        (attempt / "provenance.json").write_text(json.dumps(saved_provenance, indent=2) + "\n")
        if not refs:
            raise ValueError(f"No candidate references for {args.sample}")
        with (attempt / "sam" / "targets.tsv").open("x") as manifest:
            for ref in refs:
                identifier(ref)
                member = ref + ".fasta.gz"
                if member not in members:
                    raise ValueError(f"Missing database reference: {member}")
                reference = attempt / "references" / (ref + ".fasta")
                with archive.open(member) as compressed, gzip.GzipFile(fileobj=compressed) as source, reference.open("xb") as target:
                    shutil.copyfileobj(source, target)
                sam = attempt / "sam" / (ref + ".bam")
                if any(re.search(r"[\r\n\t]", str(path)) for path in (reference, sam)):
                    raise ValueError("Target paths cannot contain tabs or newlines")
                manifest.write(f"{reference}\t{sam}\n")
    (attempt / "candidates.txt").write_text("".join(ref + "\n" for ref in refs))
    log_stage(attempt, f"{args.sample}: mapping {len(refs)} references, {args.threads} threads")
    with (attempt / "logs" / "mapper.log").open("wb") as log:
        subprocess.run([str(args.mapper), str(args.threads), str(args.r1), str(args.r2),
                        str(attempt / "sam" / "targets.tsv")], stdout=log, stderr=subprocess.STDOUT, check=True)
    for ref in refs:
        if not (attempt / "sam" / (ref + ".bam")).is_file():
            raise RuntimeError(f"Mapper did not produce compressed SAM for {ref}")
    jobs = min(args.reference_jobs, len(refs), max(1, args.threads // 2))
    threads = max(2, args.threads // jobs)
    log_stage(attempt, f"{args.sample}: native pileup/posterior, {jobs} jobs x {threads} CPUs")
    completed = {}
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        futures = [pool.submit(process_reference, args, attempt, ref, threads) for ref in refs]
        try:
            for future in as_completed(futures):
                ref, files = future.result()
                completed[ref] = files
                log_stage(attempt, f"{args.sample}: completed {len(completed)}/{len(refs)} ({ref})")
        except BaseException:
            for future in futures:
                future.cancel()
            raise
    (attempt / "references").rmdir()
    (attempt / "reference_work").rmdir()
    if not args.keep_sam:
        (attempt / "sam" / "targets.tsv").unlink()
        (attempt / "sam").rmdir()
    # Logs and manifests are retained for audit; compressed SAM is optional.
    return refs, completed, selection


def align(args, version):
    args.output.parent.mkdir(parents=True, exist_ok=True)
    lock_path = args.output.parent / (args.output.name + ".lock")
    with lock_path.open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise RuntimeError(f"Another process owns sample output: {args.output}") from None
        if args.output.exists() or args.output.is_symlink():
            raise FileExistsError(f"Output already exists; preserving existing files: {args.output}")
        signature = provenance(args, version)
        args.work_dir.mkdir(parents=True, exist_ok=True)
        attempt = args.work_dir / args.sample
        try:
            attempt.mkdir()
        except FileExistsError:
            raise FileExistsError(f"Sample work directory already exists; preserving existing files: {attempt}") from None
        print(f"{args.sample}: attempt {attempt}", flush=True)
        (attempt / "provenance.json").write_text(json.dumps(signature, indent=2) + "\n")
        try:
            refs, outputs, selection = run_alignment(args, attempt)
            log_stage(attempt, f"{args.sample}: successful, {len(refs)} references")
            marker = {"provenance": signature, "references": refs, "outputs": outputs,
                      "reference_selection": selection}
            temporary = attempt / "align.complete.tmp"
            temporary.write_text(json.dumps(marker, indent=2) + "\n")
            temporary.rename(attempt / "align.complete")
            args.output.symlink_to(attempt, target_is_directory=True)
        except BaseException as error:
            (attempt / "failure.txt").write_text(f"{type(error).__name__}: {error}\n")
            raise
        print(f"{args.sample}: {args.output}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    build = commands.add_parser("build")
    build.add_argument("--output", type=Path, required=True)
    build.add_argument("--threads", type=int, default=4)
    build.add_argument("--source-tar", type=Path)
    sub = commands.add_parser("align")
    for flag in ("r1", "r2", "database", "mapper", "output", "work-dir"):
        sub.add_argument("--" + flag, type=Path, required=True)
    sub.add_argument("--sample", required=True)
    sub.add_argument("--candidates", type=Path)
    sub.add_argument("--hits", type=Path)
    sub.add_argument("--refs", nargs="+")
    sub.add_argument("--max-references", type=int,
                     help="Keep at most this many screened references, ranked by gather hash fractions")
    sub.add_argument("--threads", type=int, default=32)
    sub.add_argument("--reference-jobs", type=int, default=4)
    sub.add_argument("--keep-all", action="store_true")
    sub.add_argument("--keep-sam", action="store_true")
    sub.add_argument("--counts-mode", choices=("native", "structured"), default="structured")
    sub.add_argument("--counts-tool", type=Path)
    sub.add_argument("--save-raw-counts", action="store_true")
    sub.add_argument("--postprocess-mode", choices=("baseline", "fast"), default="baseline")
    worker = commands.add_parser("_reference", help=argparse.SUPPRESS)
    for flag in ("r1", "r2", "reference", "sam", "output"):
        worker.add_argument("--" + flag, type=Path, required=True)
    worker.add_argument("--sample", required=True)
    worker.add_argument("--threads", type=int, required=True)
    worker.add_argument("--keep-all", action="store_true")
    worker.add_argument("--counts-mode", choices=("native", "structured"), default="structured")
    worker.add_argument("--counts-tool", type=Path)
    worker.add_argument("--save-raw-counts", action="store_true")
    worker.add_argument("--postprocess-mode", choices=("baseline", "fast"), default="baseline")
    worker.add_argument("--profile-output", type=Path, required=True)
    args = parser.parse_args()
    for key, value in vars(args).items():
        if isinstance(value, Path):
            setattr(args, key, value.expanduser().absolute())
    if args.threads < 1:
        parser.error("--threads must be positive")
    if args.command in ("align", "_reference") and args.counts_mode == "structured":
        if args.counts_tool is None or not args.counts_tool.is_file():
            parser.error("structured counts require --counts-tool built by build_counts.py")
    if args.command == "_reference":
        reference_worker(args)
        return
    version = subprocess.check_output(["minimap2", "--version"], text=True).strip()
    if args.command == "build":
        print(build_shared(version, args.output, args.threads, args.source_tar))
        return
    identifier(args.sample)
    if args.max_references is not None and args.max_references < 1:
        parser.error("--max-references must be a positive integer")
    if args.threads < 2 or args.reference_jobs < 1:
        parser.error("align requires --threads >= 2 and --reference-jobs >= 1")
    if (args.candidates is None) != (args.hits is None):
        parser.error("--candidates and --hits must be supplied together")
    for path in (args.r1, args.r2, args.database, args.mapper, args.candidates, args.hits):
        if path is not None and not path.is_file():
            raise FileNotFoundError(path)
    if version != subprocess.check_output([str(args.mapper), "--version"], text=True).strip():
        raise RuntimeError("Shared mapper version differs from active minimap2")
    align(args, version)


if __name__ == "__main__":
    main()
