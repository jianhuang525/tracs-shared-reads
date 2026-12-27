"""Offline native unit tests. Requires a Linux C compiler, pthreads and zlib."""
import os
from pathlib import Path
import shlex
import subprocess
import sys
import tarfile
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from build_counts import patch_pileup
from build_shared import checked_index, shared_translation_unit


def extract_sources(archive, work, files):
    with tarfile.open(ROOT / "vendor" / archive) as tar:
        members = [m for m in tar if m.isfile() and
                   (m.name.endswith(".h") or Path(m.name).name in files)]
        tar.extractall(work, members=members, filter="data")


class NativeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        build = ROOT / "build"
        build.mkdir(exist_ok=True)
        temp = tempfile.TemporaryDirectory(prefix="native-tests-", dir=build)
        cls.addClassCleanup(temp.cleanup)
        cls.work = work = Path(temp.name)
        cc = shlex.split(os.environ.get("CC", "cc")) + [
            "-O1", "-ffunction-sections", "-fdata-sections", "-Wl,--gc-sections"]
        include = Path(sys.prefix) / "include"
        if (include / "zlib.h").is_file():
            cc.extend(["-I", include])

        def compile_test(name, *args):
            subprocess.run([*cc, *args, "-o", work / name, "-lz", "-lm", "-lpthread"],
                           cwd=work, env={**os.environ, "TMPDIR": str(work)}, check=True)

        extract_sources("htsbox-counts-source.tar.gz", work, {"pileup.c", "bedidx.c", "sam.c", "bgzf.c", "hts.c"})
        ht = work / "htsbox"
        (work / "pileup.c").write_text(patch_pileup((ht / "pileup.c").read_text()))
        lib = ht / "htslib"
        compile_test("counts", "-I", work, "-I", ROOT, "-I", ht, "-I", lib,
                     ROOT / "tests/native_counts.c", ht / "bedidx.c", lib / "sam.c", lib / "bgzf.c", lib / "hts.c")
        cls.versions = ("2.30", "2.31")
        for version in cls.versions:
            extract_sources(f"minimap2-v{version}.tar.gz", work, {"map.c", "seed.c", "kthread.c", "index.c", "kalloc.c"})
            source = work / f"minimap2-{version}"
            index = source / "index.c"
            index.write_text(checked_index(index.read_text()))
            compile_test("index-" + version, "-I", source, "-DHAVE_KALLOC",
                         ROOT / "tests/native_index.c", index, source / "kalloc.c")
            (source / "minimap2_shared.c").write_text(shared_translation_unit(source))
            compile_test(version, "-I", source, "-DHAVE_KALLOC", '-DTRACS_MM_VERSION="mock"',
                         "-Wl,--wrap=pthread_create", "-Wl,--wrap=pthread_join", ROOT / "tests/native_shared.c")

    def run_case(self, binary, *args, status=0, message=""):
        case = Path(tempfile.mkdtemp(dir=self.work))
        result = subprocess.run([self.work / binary, *map(str, args)], cwd=case, capture_output=True,
                                text=True, timeout=10)
        self.assertEqual(result.returncode, status, result.stderr)
        self.assertIn(message, result.stderr)
        return case

    def test_terminal_status(self):
        for code in (-1, -2, -3, -4):
            for preceding in (0, 1):
                with self.subTest(code=code, preceding=preceding):
                    case = self.run_case("counts", code, preceding, 2, status=0 if code == -1 else 2,
                                         message="" if code == -1 else f"status {code}")
                    header = (case / "result.npy").read_bytes()[:6]
                    self.assertEqual(header == b"\x93NUMPY", code == -1)

    def test_incomplete_fetch(self):
        for length in (-1, 0, 1):
            case = self.run_case("counts", -1, 0, length, status=2, message="Incomplete reference read")
            self.assertNotEqual((case / "result.npy").read_bytes()[:6], b"\x93NUMPY")

    def test_boundaries_and_index_guard(self):
        for version in self.versions:
            self.run_case(version, "groups")
            self.run_case(version, "index", status=1, message="cannot open reference stream")
            self.run_case("index-" + version, "lengths")

    def test_thread_failures(self):
        for version in self.versions:
            for kind in ("pipeline", "for", "writers"):
                for fail_at in (0, 1, 2, 3):
                    with self.subTest(version=version, kind=kind, fail_at=fail_at):
                        self.run_case(version, kind, fail_at, status=int(bool(fail_at)),
                                      message="pthread_create" if fail_at else "")
            self.run_case(version, "write-error", status=1, message="cannot open structured BAM")

    def test_finalize(self):
        for version in self.versions:
            ok = self.run_case(version, "ok")
            size = (ok / "output").stat().st_size - 28
            eof = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
            self.assertEqual((ok / "output").read_bytes()[-28:], eof)
            missing = self.run_case(version, "missing", status=1, message="cannot open structured BAM")
            self.assertFalse((missing / "output").exists())
            self.assertEqual((missing / "moved").stat().st_size, size)
            for kind in ("short", "replaced"):
                case = self.run_case(version, kind, status=1, message="length changed")
                self.assertEqual((case / "output").stat().st_size, size - (kind == "short"))


if __name__ == "__main__":
    unittest.main()
