"""Offline, content-addressed build of the original htsbox counting kernel."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import shlex
import subprocess
import tarfile


def build_counts(output, threads=4):
    output = Path(output).absolute()
    here = Path(__file__).resolve().parent
    archive = here / "vendor" / "htsbox-counts-source.tar.gz"
    zlib_archive = here / "vendor" / "zlib-1.4.tar.gz"
    digest = hashlib.sha256()
    for path in (archive, zlib_archive, here / "counts_sink.h", Path(__file__)):
        digest.update(path.read_bytes())
    signature = digest.hexdigest()
    marker = output / "build_counts.json"
    if marker.exists():
        saved = json.loads(marker.read_text())
        if saved["source_sha256"] != signature:
            raise RuntimeError("Counts build changed; choose a new output directory")
        binary = output / "htsbox-counts"
        if hashlib.sha256(binary.read_bytes()).hexdigest() != saved["binary_sha256"]:
            raise RuntimeError("Counts binary hash mismatch")
        return binary
    output.mkdir(parents=True, exist_ok=True)
    source = output / "htsbox"
    if source.exists():
        raise FileExistsError(source)
    for source_archive in (archive, zlib_archive):
        with tarfile.open(source_archive) as tar:
            for member in tar.getmembers():
                if not (output / member.name).resolve().is_relative_to(output.resolve()) or member.issym() or member.islnk():
                    raise ValueError("Unsafe source archive member")
            tar.extractall(output)
    cc = shlex.split(os.environ.get("CC", "cc"))
    zlib_source = output / "zlib-1.4"
    zlib_library = zlib_source / "libz.a"
    subprocess.run(["sh", "./configure", "--static"], cwd=zlib_source, check=True,
                   env={**os.environ, "CC": shlex.join(cc)})
    subprocess.run(["make", "-j", str(threads), "libz.a"], cwd=zlib_source, check=True)
    shutil.copyfile(here / "counts_sink.h", source / "counts_sink.h")
    path = source / "pileup.c"
    text = path.read_text()
    replacements = {
        "int main_pileup(int argc, char *argv[])": '#include "counts_sink.h"\n\nint main_pileup(int argc, char *argv[])',
        "\tvoid *bed = 0;": "\tvoid *bed = 0;\n\tcounts_sink_t counts_sink;",
        "\t// the core multi-pileup loop": "\tcounts_sink = counts_open(fai, h, n == 1 && !reg && !bed && !is_vcf && !is_fa && !var_only && show_2strand && !qual_as_depth);\n\t// the core multi-pileup loop",
        "\t\t\t} else { // print VCF or allele summary": "\t\t\t} else { // print VCF or allele summary\n\t\t\t\tcounts_put(&counts_sink, &aux, tid, pos, ref && pos < l_ref ? ref[pos] : 'N');",
        "\tbam_hdr_destroy(h);": "\tcounts_close(&counts_sink);\n\tbam_hdr_destroy(h);",
        "\treturn 0;\n}": "\treturn fflush(stdout) || ferror(stdout) ? 2 : 0;\n}",
    }
    for old, new in replacements.items():
        if text.count(old) != 1:
            raise RuntimeError(f"Unexpected htsbox source block: {old}")
        text = text.replace(old, new)
    path.write_text(text)
    makefile = source / "Makefile"
    text = makefile.read_text()
    if text.count("-lpthread -lz -lm") != 1:
        raise RuntimeError("Unsupported htsbox zlib link block")
    makefile.write_text(text.replace("-lpthread -lz -lm", f"-lpthread {shlex.quote(str(zlib_library))} -lm"))
    subprocess.run(["make", "-j", str(threads), f"CC={shlex.join(cc)}",
        "CFLAGS=-g -Wall -Wc++-compat -Wno-unused-function -O2 -I" + shlex.quote(str(zlib_source))],
        cwd=source, check=True)
    binary = output / "htsbox-counts"
    shutil.copyfile(source / "htsbox", binary)
    binary.chmod(0o755)
    marker.write_text(json.dumps({"source_sha256": signature,
        "binary_sha256": hashlib.sha256(binary.read_bytes()).hexdigest()}, indent=2) + "\n")
    return binary


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()
    print(build_counts(args.output, args.threads))
