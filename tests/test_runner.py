"""Offline runner regressions. Child processes, tools and worker calls are mocked."""
import csv
from concurrent.futures import ThreadPoolExecutor
from contextlib import redirect_stderr, redirect_stdout
import io
import json
import os
from pathlib import Path
import signal
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

from counts_io import CountsCapture
from post_profile import PostProfile
import run_samples as batch
import runner_io
import tracs_shared as runner


def fake_work(args, attempt):
    selection = {"selected_references": ["item"]}
    runner_io.atomic_json(attempt / "provenance.json", {"sample": args.sample, "reference_selection": selection})
    result = attempt / (args.sample + "_result")
    result.write_bytes(b"done")
    return ["item"], {"item": [{"name": result.name, "bytes": 4}]}, selection


class RunnerTest(unittest.TestCase):
    def setUp(self):
        build = Path(__file__).resolve().parents[1] / "build"
        build.mkdir(exist_ok=True)
        directory = tempfile.TemporaryDirectory(prefix="runner-", dir=build)
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.args = self.sample("A")
        self.attempt = self.args.work_dir / "A"
        self.enterContext(redirect_stdout(io.StringIO()))
        self.enterContext(redirect_stderr(io.StringIO()))
        self.enterContext(patch.object(runner, "provenance", side_effect=lambda args, version: {"sample": args.sample}))
        self.compute = self.enterContext(patch.object(runner, "run_alignment", side_effect=fake_work))

    def sample(self, name):
        return SimpleNamespace(sample=name, work_dir=self.root / "align_work",
                               output=self.root / "align_out" / name)

    def fail_link(self):
        with patch.object(Path, "symlink_to", side_effect=OSError("cannot create link")):
            with self.assertRaisesRegex(OSError, "cannot create link"):
                runner.align(self.args, "mock")

    def test_overlapping_paths_fail_before_computing(self):
        for dest in (self.attempt, self.attempt / "link", self.attempt.parent):
            with self.subTest(dest=dest):
                self.args.output = dest
                with self.assertRaisesRegex(ValueError, "must be separate"):
                    runner.align(self.args, "mock")
                self.compute.assert_not_called()
                self.assertFalse(self.attempt.exists())

    def test_recover_link_only(self):
        self.fail_link()
        progress = self.attempt / "progress.log"
        self.assertIn("publication failed", progress.read_text())
        self.assertNotIn("successful", progress.read_text())
        self.assertTrue((self.attempt / "align.computed").is_file())
        self.assertFalse((self.attempt / "align.complete").exists())
        self.assertFalse((self.attempt / "failure.txt").exists())
        result = self.attempt / "A_result"
        before = result.stat()
        with self.assertRaises(FileExistsError):
            runner.align(self.args, "mock")
        with patch.object(sys, "argv", ["runner", "recover-link", "--sample", "A",
                                        "--work-dir", str(self.args.work_dir), "--output", str(self.args.output)]), \
                patch.object(runner.subprocess, "check_output", side_effect=AssertionError):
            runner.main()
        self.compute.assert_called_once()
        self.assertEqual(before.st_ino, result.stat().st_ino)
        self.assertEqual(before.st_mtime_ns, result.stat().st_mtime_ns)
        runner_io.check_published(self.args.output, self.attempt, "A")
        self.assertEqual(progress.read_text().count("successful"), 1)

    def test_recover_protects_other_paths_and_damaged_files(self):
        self.fail_link()
        with self.assertRaises(ValueError):
            runner.recover_link(SimpleNamespace(**{**vars(self.args), "output": self.args.output.with_name("B")}))
        self.assertFalse((self.root / "align_locks" / "B").exists())
        self.args.output.symlink_to(self.root / "missing")
        with self.assertRaises((OSError, ValueError)):
            runner.recover_link(self.args)
        self.assertEqual(self.args.output.readlink(), self.root / "missing")
        self.args.output.unlink()
        (self.attempt / "A_result").write_bytes(b"x")
        with self.assertRaises(ValueError):
            runner.recover_link(self.args)
        self.assertFalse(os.path.lexists(self.args.output))
        self.assertFalse((self.attempt / "align.complete").exists())

    def test_recovery_keeps_existing_directory_and_completion_record(self):
        runner.align(self.args, "mock")
        complete = self.attempt / "align.complete"
        original = complete.stat()
        self.args.output.unlink()
        self.args.output.mkdir()
        with self.assertRaises(FileExistsError):
            runner.recover_link(self.args)
        self.assertFalse(self.args.output.is_symlink())
        self.args.output.rmdir()
        runner.recover_link(self.args)
        runner_io.check_published(self.args.output, self.attempt, "A")
        self.assertEqual(original.st_ino, complete.stat().st_ino)
        self.assertEqual(original.st_mtime_ns, complete.stat().st_mtime_ns)
        self.compute.assert_called_once()

    def test_reject_inconsistent_or_unsafe_computed_manifest(self):
        self.fail_link()
        record = self.attempt / "align.computed"
        previous = record.read_text()
        for change in ("empty", "duplicate", "traversal", "wrong_sample", "wrong_selection", "bad_size"):
            with self.subTest(change=change):
                marker = json.loads(previous)
                entries = marker["outputs"]["item"]
                if change == "empty":
                    entries.clear()
                elif change == "duplicate":
                    entries.append(entries[0])
                elif change == "traversal":
                    entries[0]["name"] = "A_dir/../A_result"
                elif change == "wrong_sample":
                    marker["provenance"]["sample"] = "B"
                elif change == "wrong_selection":
                    marker["reference_selection"]["selected_references"] = ["other"]
                elif change == "bad_size":
                    entries[0]["bytes"] = 4.0
                runner_io.atomic_json(record, marker)
                with self.assertRaises(ValueError):
                    runner.recover_link(self.args)
                self.assertFalse(os.path.lexists(self.args.output))

    def test_recovery_after_marker_write_failure(self):
        original = runner.atomic_json

        def write(path, *args, **kwargs):
            if path.name == "align.complete":
                raise OSError("marker error")
            original(path, *args, **kwargs)

        with patch.object(runner, "atomic_json", side_effect=write), self.assertRaisesRegex(OSError, "marker"):
            runner.align(self.args, "mock")
        self.assertTrue(self.args.output.is_symlink())
        link = self.args.output.lstat()
        runner.recover_link(self.args)
        self.assertEqual(link.st_ino, self.args.output.lstat().st_ino)
        runner_io.check_published(self.args.output, self.attempt, "A")
        self.compute.assert_called_once()

    def test_failed_attempt_cannot_be_recovered(self):
        self.compute.side_effect = RuntimeError("work failed")
        with self.assertRaisesRegex(RuntimeError, "work failed"):
            runner.align(self.args, "mock")
        self.assertTrue((self.attempt / "failure.txt").is_file())
        with self.assertRaises(ValueError):
            runner.recover_link(self.args)
        self.assertFalse(os.path.lexists(self.args.output))

    def test_lock_order_and_contention(self):
        for order in (("A", "A.lock"), ("B.lock", "B")):
            for name in order:
                runner.align(self.sample(name), "mock")
        self.assertEqual(len(list((self.root / "align_out").iterdir())), 4)
        def contend(name):
            with runner.output_lock(self.sample(name).output):
                return name

        with runner.output_lock(self.args.output), ThreadPoolExecutor(max_workers=2) as pool:
            distinct = pool.submit(contend, "A.lock")
            duplicate = pool.submit(contend, "A")
            self.assertEqual(distinct.result(), "A.lock")
            with self.assertRaisesRegex(RuntimeError, "Another process"):
                duplicate.result()

    def test_mapper_named_worker_preserves_mapper_log(self):
        for name in ("reference_work", "logs", "logs/workers", "references"):
            (self.root / name).mkdir()
        main = self.root / "logs" / "mapper.log"
        main.write_bytes(b"original")
        (self.root / "references" / "mapper.fasta").touch()
        args = SimpleNamespace(**vars(self.args), r1="one", r2="two", postprocess_mode="baseline",
                               counts_mode="native", counts_tool=None, save_raw_counts=False,
                               keep_all=False, keep_sam=True)
        with patch.object(runner.subprocess, "run", side_effect=lambda *a, stdout, **kw: stdout.write(b"child")):
            runner.process_reference(args, self.root, "mapper", 2)
        self.assertEqual(main.read_bytes(), b"original")
        self.assertEqual((main.parent / "workers" / main.name).read_bytes(), b"child")

    def test_module_restored_even_on_setup_error(self):
        module = SimpleNamespace(align_and_pileup=object(), gzip=object(), find_dirichlet_priors=object(),
                                 calculate_posteriors=object(), align_parser=Mock())
        original = vars(module).copy()
        args = SimpleNamespace(sample="A", r1="one", r2="two", reference=Path("item"), threads=2,
                               output=self.root, keep_all=False, profile_output=self.root / "profile.json",
                               save_raw_counts=False, counts_mode="native", postprocess_mode="baseline")
        for failure in ("timed", "verified_align"):
            profile = PostProfile(args.reference, "baseline")
            target = profile if failure == "timed" else runner
            with patch.dict(os.environ), patch.object(runner.importlib, "import_module", return_value=module), \
                    patch.object(target, failure, side_effect=RuntimeError("validation")), \
                    self.assertRaisesRegex(RuntimeError, "validation"):
                runner.reference_worker_profiled(args, profile)
            self.assertEqual(vars(module), original)

    def test_worker_error_preserved_when_profile_fails(self):
        args = SimpleNamespace(reference="item", postprocess_mode="baseline",
                               profile_output=self.root / "profile.json", output=self.root)
        with patch.object(PostProfile, "finish", side_effect=OSError("profile error")), \
                patch.object(runner, "reference_worker_profiled", side_effect=ValueError("worker error")) as work:
            with self.assertRaisesRegex(ValueError, "worker error") as raised:
                runner.reference_worker(args)
            self.assertIn("profile error", str(raised.exception.__notes__))
            work.side_effect = None
            with self.assertRaisesRegex(OSError, "profile error"):
                runner.reference_worker(args)

    def test_statistics_preserve_previous_json_on_partial_write(self):
        def broken(data, handle, **kwargs):
            handle.write("{")
            raise OSError("write error")

        path = self.root / "state.json"
        capture = CountsCapture(path)
        profile = PostProfile("item", "baseline")
        capture.state("previous")
        for operation in (lambda: capture.state("new"), lambda: profile.finish(path, self.root, "failed")):
            with patch.object(runner_io.json, "dump", side_effect=broken), self.assertRaises(OSError):
                operation()
            self.assertEqual(json.loads(path.read_text()), {"state": "previous"})
            self.assertEqual(list(self.root.iterdir()), [path])
        profile.finish(path, self.root, "complete")
        self.assertEqual(json.loads(path.read_text())["status"], "complete")

    def test_atomic_publish_never_replaces_existing_destination(self):
        path = self.root / "record"
        path.write_text("original")
        with self.assertRaises(FileExistsError):
            runner_io.atomic_json(path, {}, replace=False)
        self.assertEqual(path.read_text(), "original")
        with patch.object(Path, "replace", side_effect=OSError("replace failed")), \
                self.assertRaisesRegex(OSError, "replace failed"):
            runner_io.atomic_json(path, {})
        self.assertEqual(path.read_text(), "original")
        self.assertEqual(list(self.root.iterdir()), [path])

    def run_batch(self, case):
        root = self.root / case
        tool = self.root / "stub"
        tool.touch(mode=0o700)
        samples = self.root / "samples.tsv"
        text = "sample\tr1\tr2\nA\tstub\tstub\n"
        if case == "launch_failure":
            text += "B\tstub\tstub\n"
        samples.write_text(text)
        argv = ["batch", "--samples", str(samples), "--database", str(tool), "--output", str(root),
                "--mapper", str(tool), "--counts-tool", str(tool), "--jobs", "1"]
        handlers = {}
        original_save = batch.save_state

        def interrupt(stage):
            if case == stage:
                handlers[signal.SIGTERM](signal.SIGTERM, None)
                handlers[signal.SIGINT](signal.SIGINT, None)

        def launch(command, **kwargs):
            if case == "launch_failure":
                raise OSError("failed to spawn")
            self.assertTrue(kwargs["start_new_session"])
            interrupt("launch")
            child = Mock(pid=101)
            child.wait.return_value = 0
            child.poll.side_effect = lambda: interrupt("poll") or 0
            args = SimpleNamespace(output=root / "align_out" / "A", sample="A", work_dir=root / "align_work")
            runner.align(args, "mock")
            attempt = args.work_dir / args.sample
            complete = attempt / "align.complete"
            result = attempt / "A_result"
            if case in ("wrong", "dangling"):
                args.output.unlink()
                args.output.symlink_to(self.root if case == "wrong" else self.root / "missing")
            elif case == "missing":
                result.unlink()
            elif case == "truncated":
                result.write_bytes(b"no")
            elif case == "symlink":
                result.rename(self.root / "other")
                result.symlink_to(self.root / "other")
            elif case == "invalid_json":
                complete.write_text("{")
            elif case == "incomplete":
                marker = json.loads(complete.read_text())
                marker["outputs"].clear()
                runner_io.atomic_json(complete, marker)
            return child

        def save(directory, rows, identity, state):
            if state != "running":
                interrupt("terminal_write")
            original_save(directory, rows, identity, state)

        def stop(groups):
            if not groups:
                interrupt("cleanup")

        def identity(pid):
            return {"pid": pid, "pgid": pid, "start_ticks": 1}

        output = io.StringIO()
        with patch.object(sys, "argv", argv), patch.object(batch, "process_identity", side_effect=identity), \
                patch.object(batch.signal, "signal", side_effect=handlers.__setitem__), \
                patch.object(batch.subprocess, "Popen", side_effect=launch), \
                patch.object(batch, "stop_groups", side_effect=stop), \
                patch.object(batch, "save_state", side_effect=save), redirect_stdout(output):
            code = batch.main()
        record = json.loads((root / "run_identity.json").read_text())
        self.assertIn(f"Batch {record['state']}:", output.getvalue())
        self.assertEqual(record["exit_code"], code)
        with (root / "status.tsv").open() as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        return record, rows

    def test_batch_rejects_false_success(self):
        for case in ("wrong", "dangling", "missing", "truncated", "symlink", "invalid_json", "incomplete"):
            with self.subTest(case=case):
                record, rows = self.run_batch(case)
                self.assertEqual((record["state"], record["exit_code"]), ("failed", 1))
                self.assertEqual((rows[0]["state"], rows[0]["exit_code"]), ("failed", "1"))
                self.assertIn("Batch check failed", Path(rows[0]["log"]).read_text())

    def test_batch_accepts_valid_link(self):
        record, rows = self.run_batch("valid")
        self.assertEqual((record["state"], record["exit_code"]), ("complete", 0))
        self.assertEqual(rows[0]["state"], "complete")

    def test_signal_before_and_after_terminal_decision(self):
        for case in ("launch", "poll", "cleanup"):
            with self.subTest(case=case):
                record, rows = self.run_batch(case)
                self.assertEqual((record["state"], record["exit_code"], record["stop_signal"]),
                                 ("interrupted", 143, signal.SIGTERM))
                self.assertEqual(rows[0]["state"], "complete" if case == "cleanup" else "interrupted")
        record, rows = self.run_batch("terminal_write")
        self.assertEqual((record["state"], record["exit_code"], record["stop_signal"]), ("complete", 0, 0))

    def test_launch_failure_distinct_from_unscheduled(self):
        record, rows = self.run_batch("launch_failure")
        self.assertEqual((record["state"], record["exit_code"]), ("failed", 1))
        self.assertEqual(record["launch_failed_sample"], "A")
        self.assertIn("failed to spawn", record["error"])
        self.assertEqual([row["state"] for row in rows], ["failed", "cancelled"])
        self.assertEqual(rows[0]["pid"], "")
        self.assertEqual(rows[0]["exit_code"], "")
