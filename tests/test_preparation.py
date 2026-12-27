"""Offline checks of installation gates, launch receipts, and preparation failures."""
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import prepare_references as prep


class PreparationTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)
        self.dest = self.base / "output"
        self.receipt = self.dest / "prepare-status.json"
        self.listing = self.base / "ids"
        self.listing.write_text("one\ntwo\n")
        for name in ("one.fa", "two.fa"):
            (self.base / name).write_text("placeholder")
        self.argv = ["prepare_references.py", "--genome-list", str(self.listing),
                     "--genome-dir", str(self.base), "--output", str(self.dest)]

    def test_validation_failure_preserves_previous_progress(self):
        with patch.object(sys, "argv", self.argv), patch.object(prep, "validate_fasta",
                side_effect=[None, ValueError("bad file")]), patch.object(prep.subprocess, "run") as run:
            with self.assertRaisesRegex(ValueError, "bad file"):
                prep.main()
            saved = self.receipt.read_bytes()
            state = json.loads(saved)
            self.assertEqual((state["state"], state["last_verified"], state["current"], state["verified"]),
                             ("failed", "one", "two", 1))
            with self.assertRaises(FileExistsError):
                prep.main()
            self.assertEqual(saved, self.receipt.read_bytes())
            run.assert_not_called()

    def test_external_failure(self):
        with patch.object(sys, "argv", self.argv), patch.object(prep, "validate_fasta"), \
                patch.object(prep.subprocess, "run", side_effect=OSError("mock failure")):
            with self.assertRaises(OSError):
                prep.main()
        state = json.loads(self.receipt.read_text())
        self.assertEqual((state["state"], state["stage"]), ("failed", "build"))

    def test_archive_failure(self):
        with patch.object(sys, "argv", self.argv), patch.object(prep, "validate_fasta"), \
                patch.object(prep.subprocess, "run"):
            with self.assertRaises(FileNotFoundError):
                prep.main()
        state = json.loads(self.receipt.read_text())
        self.assertEqual((state["state"], state["stage"]), ("failed", "verify_archive"))

    def test_receipt_after_verification(self):
        def fake_build(*args, **kwargs):
            with ZipFile(self.dest / "species_377.zip", "x") as z:
                for name in ("sourmashDB.sbt.zip", "one.fasta.gz", "two.fasta.gz"):
                    z.writestr(name, b"fake")
        with patch.object(sys, "argv", self.argv), patch.object(prep, "validate_fasta"), \
                patch.object(prep.subprocess, "run", side_effect=fake_build):
            prep.main()
        state = json.loads(self.receipt.read_text())
        self.assertEqual((state["state"], state["stage"], state["verified"]), ("complete", "verified", 2))

    def test_exact_build_gate(self):
        script = (ROOT / "install.sh").read_text()
        gate = script[script.index("case \"$version\""):script.index("esac")+4]
        for version in ["2.30-r1287", "2.31-r1302", "2.31", "2.30", "2.31-r1", "2.30-r1287suffix"]:
            p = subprocess.run(["bash", "-c", gate], env={**os.environ, "version": version},
                               capture_output=True)
            self.assertEqual(p.returncode == 0, version in ("2.30-r1287", "2.31-r1302"), version)

    def test_example_double_launch(self):
        blocks = re.findall(r"^```bash\n(.*?)^```", (ROOT / "README.md").read_text(), re.M | re.S)
        commands = [s for s in blocks if "nohup bash" in s]
        self.assertEqual(len(commands), 2)
        # Run only the launch wrappers. Never execute their workload, even if the example changes.
        for name, command in zip(("reference_377", "shared_reads"), commands):
            self.assertEqual(command.count("nohup bash -c '"), 1)
            start = command.index("nohup bash -c '")+len("nohup bash -c '")
            end = command.index("result=$?", start)
            wrapper = command[:start] + "\n        true\n        " + command[end:]
            cmd = "conda(){ :; }\n" + wrapper + "\nrc=$?\nwait\nexit $rc"
            env = {**os.environ, "TRACS_PROJECT": str(self.base)}
            args = ["bash", "-c", cmd]
            subprocess.run(args, cwd=self.base, env=env, check=True)
            receipt = self.base / (name + ".run")
            self.assertEqual((receipt / "exit.code").read_text(), "0\n")
            sentinel = receipt / "launch.log"
            sentinel.write_text("preserve")
            before = {p.name: p.read_bytes() for p in receipt.iterdir()}
            p = subprocess.run(args, cwd=self.base, env=env, capture_output=True)
            self.assertNotEqual(p.returncode, 0)
            self.assertEqual(before, {p.name: p.read_bytes() for p in receipt.iterdir()})
            if name == "reference_377":
                target = self.base / name
                target.mkdir()
                (target / "species_377.zip").touch()
                (target / "prepare-status.json").write_text('{"state":"complete"}')


if __name__ == "__main__":
    unittest.main()
