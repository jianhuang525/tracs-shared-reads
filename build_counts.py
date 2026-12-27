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


def patch_pileup(text):
    # bam_mplp_auto folds callback errors into EOF. Keep the terminal status
    # on the input itself, including when the iterator drains buffered records.
    replacements = {
        "} aux_t;": "\tint read_status;\n} aux_t;",
        "\tif (ret < 0) return ret;": (
            "\tif (ret >= 0 && b->core.tid >= aux->h->n_targets) ret = -5;\n"
            "\tif (ret < 0 && aux->read_status >= -1) aux->read_status = ret;\n"
            "\tif (ret < 0) return ret;"),
        "int main_pileup(int argc, char *argv[])": '#include "counts_sink.h"\n\nint main_pileup(int argc, char *argv[])',
        "\tvoid *bed = 0;": "\tvoid *bed = 0;\n\tcounts_sink_t counts_sink;\n\tint failed = 0;",
        "\t\thtmp = bam_hdr_read(data[i]->fp);": (
            "\t\thtmp = data[i]->fp ? bam_hdr_read(data[i]->fp) : NULL;\n"
            '\t\tif (!htmp) { fprintf(stderr, "Cannot read BAM header: %s\\n", argv[optind+i]); return 2; }'),
        "\t// the core multi-pileup loop": (
            "\tcounts_sink = counts_open(fai, h, n == 1 && !reg && !bed && !is_vcf && !is_fa && !var_only && show_2strand && !qual_as_depth);\n"
            "\t// the core multi-pileup loop"),
        "\t\tif (pos < beg || pos >= end) continue;": (
            "\t\tif (counts_sink.values && (tid < 0 || tid >= h->n_targets || pos < 0 || (uint32_t)pos >= h->target_len[tid])) {\n"
            '\t\t\tfprintf(stderr, "Position outside structured counts reference\\n"); failed = 1; break;\n'
            "\t\t}\n\t\tif (pos < beg || pos >= end) continue;"),
        "\t\t\t\tref = fai_fetch(fai, h->target_name[tid], &l_ref);": (
            "\t\t\t\tref = fai_fetch(fai, h->target_name[tid], &l_ref);\n"
            "\t\t\t\tif (counts_sink.values && !counts_reference_ok(ref, l_ref, h->target_len[tid])) { failed = 1; break; }"),
        "\t\t\t} else { // print VCF or allele summary": (
            "\t\t\t} else { // print VCF or allele summary\n"
            "\t\t\t\tif (counts_sink.values) counts_put(&counts_sink, &aux, tid, pos, ref[pos]);"),
        "\t\tbgzf_close(data[i]->fp);": (
            "\t\tif (data[i]->read_status != -1 && !failed) {\n"
            '\t\t\tfprintf(stderr, "BAM read failed: %s (status %d)\\n", argv[optind+i], data[i]->read_status);\n'
            "\t\t\tfailed = 1;\n\t\t}\n"
            '\t\tif (bgzf_close(data[i]->fp)) { fprintf(stderr, "Cannot close BAM: %s\\n", argv[optind+i]); failed = 1; }'),
        "\treturn 0;\n}": (
            "\tif (fflush(stdout) || ferror(stdout)) failed = 1;\n"
            "\tcounts_close(&counts_sink, !failed);\n\treturn failed ? 2 : 0;\n}"),
    }
    for old, new in replacements.items():
        if text.count(old) != 1:
            raise RuntimeError(f"Unexpected htsbox source block: {old}")
        text = text.replace(old, new)
    return text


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
    path.write_text(patch_pileup(path.read_text()))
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
