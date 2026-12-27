#!/usr/bin/env python3
"""Run a new batch with native screening and the verified shared-read algorithm."""
import argparse
import csv
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import re
import signal
import subprocess
import sys
import time

from runner_io import check_published


def timestamp():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def process_identity(pid):
    # Field 22 is relative to boot; it disambiguates a subsequently reused PID.
    stat = Path(f"/proc/{pid}/stat").read_text().rsplit(")", 1)[1].split()
    return {"pid": pid, "pgid": os.getpgid(pid), "start_ticks": int(stat[19])}


def save_state(root, rows, identity, state):
    temporary = root / "status.tsv.tmp"
    with temporary.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(root / "status.tsv")
    identity["state"] = state
    identity["updated_at"] = timestamp()
    temporary = root / "run_identity.json.tmp"
    temporary.write_text(json.dumps(identity, indent=2) + "\n")
    temporary.replace(root / "run_identity.json")


def stop_groups(groups):
    # Every PGID here was created by this batch with start_new_session=True.
    for pgid in groups:
        try:
            os.killpg(pgid, signal.SIGTERM)
        except ProcessLookupError:
            pass
    deadline = time.monotonic() + 5
    remaining = set(groups)
    while remaining and time.monotonic() < deadline:
        for pgid in list(remaining):
            try:
                os.killpg(pgid, 0)
            except ProcessLookupError:
                remaining.remove(pgid)
        if remaining:
            time.sleep(0.1)
    for pgid in remaining:
        try:
            os.killpg(pgid, signal.SIGKILL)
        except ProcessLookupError:
            pass


def main():
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", type=Path, required=True,
                        help="TSV with sample, r1, r2 header; relative reads resolve against TSV directory")
    parser.add_argument("--database", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True, help="New batch directory (must not exist)")
    parser.add_argument("--jobs", type=int, default=5, help="Concurrent samples")
    parser.add_argument("--threads", type=int, default=32, help="Threads per sample")
    parser.add_argument("--reference-jobs", type=int, default=4)
    parser.add_argument("--mapper", type=Path, default=here / "build/mapper/minimap2-tracs-shared")
    parser.add_argument("--counts-tool", type=Path, default=here / "build/counts/htsbox-counts")
    args = parser.parse_args()
    if sys.platform != "linux":
        parser.error("Run this batch entry point on Linux/Ubuntu")
    if args.jobs < 1 or args.threads < 2 or args.reference_jobs < 1:
        parser.error("Requires --jobs >= 1, --threads >= 2, --reference-jobs >= 1")
    if args.output.expanduser().is_symlink():
        parser.error(f"Batch directory is an existing symlink: {args.output}")
    for key in ("samples", "database", "output", "mapper", "counts_tool"):
        setattr(args, key, getattr(args, key).expanduser().resolve())
    root = args.output
    if root.exists() or root.is_symlink():
        parser.error(f"Batch directory already exists: {root}")
    for path in (args.samples, args.database, args.mapper, args.counts_tool, here / "tracs_shared.py"):
        if not path.is_file():
            parser.error(f"Missing input/tool: {path}")
    for path in (args.mapper, args.counts_tool):
        if not os.access(path, os.X_OK):
            parser.error(f"Tool is not executable: {path}")
    if not re.fullmatch(r"[A-Za-z0-9_./-]+", str(root)):
        parser.error("Native screening requires an output path without spaces or shell characters")
    samples = []
    seen = set()
    with args.samples.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames != ["sample", "r1", "r2"]:
            parser.error("Samples TSV must have exactly this header: sample<TAB>r1<TAB>r2")
        for line, row in enumerate(reader, 2):
            sample = row["sample"]
            if None in row or any(value is None or not value.strip() for value in row.values()):
                parser.error(f"Incomplete TSV row {line}")
            if not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", sample):
                parser.error(f"Invalid sample ID on row {line}: {sample!r}")
            if sample in seen:
                parser.error(f"Duplicate sample ID: {sample}")
            seen.add(sample)
            reads = []
            for column in ("r1", "r2"):
                path = Path(row[column]).expanduser()
                if not path.is_absolute():
                    path = args.samples.parent / path
                path = path.resolve()
                if not path.is_file() or not os.access(path, os.R_OK):
                    parser.error(f"Missing/unreadable {column} for {sample}: {path}")
                if not re.fullmatch(r"[A-Za-z0-9_./-]+", str(path)):
                    parser.error(f"Native screening requires a read path without spaces or shell characters: {path}")
                reads.append(path)
            samples.append((sample, *reads))
    if not samples:
        parser.error("Samples TSV is empty")

    root.mkdir(parents=True, exist_ok=False)
    for name in ("align_work", "align_out", "logs"):
        (root / name).mkdir()
    identity = {**process_identity(os.getpid()),
                "boot_id": Path("/proc/sys/kernel/random/boot_id").read_text().strip(),
                "started_at": timestamp(), "argv": sys.argv,
                "samples": str(args.samples), "database": str(args.database),
                "output": str(root), "jobs": args.jobs, "threads_per_sample": args.threads,
                "reference_jobs": args.reference_jobs, "children": {}}
    (root / "run.pid").write_text(str(os.getpid()) + "\n")
    rows = [{"sample": sample, "state": "pending", "pid": "", "pgid": "",
             "start_ticks": "", "started_at": "", "finished_at": "", "exit_code": "",
             "output": str(root / "align_out" / sample), "log": str(root / "logs" / f"{sample}.log")}
            for sample, _, _ in samples]
    active = {}
    stop_signal = 0
    next_sample = 0
    error = None

    def request_stop(signum, frame):
        nonlocal stop_signal
        if not stop_signal:
            stop_signal = signum

    for signum in (signal.SIGTERM, signal.SIGINT):
        signal.signal(signum, request_stop)
    try:
        save_state(root, rows, identity, "running")
        while not stop_signal and (active or next_sample < len(samples)):
            while len(active) < args.jobs and next_sample < len(samples) and not stop_signal:
                index = next_sample
                sample, r1, r2 = samples[index]
                command = [sys.executable, str(here / "tracs_shared.py"), "align",
                           "--sample", sample, "--r1", str(r1), "--r2", str(r2),
                           "--database", str(args.database), "--mapper", str(args.mapper),
                           "--counts-tool", str(args.counts_tool),
                           "--output", rows[index]["output"], "--work-dir", str(root / "align_work"),
                           "--threads", str(args.threads), "--reference-jobs", str(args.reference_jobs),
                           "--counts-mode", "structured", "--postprocess-mode", "fast", "--keep-all"]
                try:
                    with Path(rows[index]["log"]).open("xb") as log:
                        process = subprocess.Popen(command, stdout=log, stderr=subprocess.STDOUT,
                                                   start_new_session=True)
                        # Register before even closing the log can raise.
                        active[index] = process
                        identity["children"][sample] = {"pid": process.pid, "pgid": process.pid,
                                                        "command": command}
                except Exception:
                    if index not in active:
                        rows[index].update(state="failed", finished_at=timestamp())
                        identity["launch_failed_sample"] = sample
                    raise
                child = process_identity(process.pid)
                identity["children"][sample] = {**child, "command": command}
                rows[index].update(child, state="running", started_at=timestamp())
                next_sample += 1
                save_state(root, rows, identity, "running")
            for index, process in list(active.items()):
                if stop_signal:
                    break
                code = process.poll()
                if stop_signal:
                    break
                if code is None:
                    continue
                # Also collect any orphaned mapper/workers left by a failed align.
                stop_groups([process.pid])
                sample = samples[index][0]
                if code == 0:
                    try:
                        check_published(root / "align_out" / sample, root / "align_work" / sample, sample)
                    except (OSError, ValueError, RuntimeError) as exc:
                        with Path(rows[index]["log"]).open("a") as log:
                            log.write(f"\nBatch check failed: {exc}\n")
                        code = 1
                rows[index].update(state="complete" if code == 0 else "failed",
                                   exit_code=code, finished_at=timestamp())
                identity["children"][sample]["exit_code"] = code
                del active[index]
                save_state(root, rows, identity, "running")
            if active and not stop_signal:
                time.sleep(0.2)
    except KeyboardInterrupt:
        request_stop(signal.SIGINT, None)
    except BaseException as exception:
        error = exception
        identity["error"] = f"{type(exception).__name__}: {exception}"
    finally:
        stop_groups([process.pid for process in active.values()])
        for index, process in active.items():
            code = process.wait()
            rows[index].update(state="interrupted" if stop_signal else "failed",
                               exit_code=code, finished_at=timestamp())
            identity["children"][samples[index][0]]["exit_code"] = code
        for row in rows:
            if row["state"] == "pending":
                row.update(state="cancelled", finished_at=timestamp())
        identity["finished_at"] = timestamp()
        # Freeze one decision after cleanup. A later signal during the final
        # write or print must not change just the process exit status.
        terminal_signal = stop_signal
        if terminal_signal:
            state, exit_code = "interrupted", 128 + terminal_signal
        elif error is not None or any(row["state"] != "complete" for row in rows):
            state, exit_code = "failed", 1
        else:
            state, exit_code = "complete", 0
        identity.update(stop_signal=terminal_signal, exit_code=exit_code)
        save_state(root, rows, identity, state)
    if error is not None:
        print(identity["error"], file=sys.stderr)
    print(f"Batch {state}: {root / 'status.tsv'}", flush=True)
    return exit_code


if __name__ == "__main__":
    sys.exit(main())
