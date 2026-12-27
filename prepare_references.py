"""Prepare the selected genomes and build their native TRACS reference database."""
import argparse
from collections import Counter
import csv
import gzip
from pathlib import Path
import re
import shutil
import subprocess
import sys
from zipfile import ZipFile

from runner_io import atomic_json


def validate_fasta(path):
    opener = gzip.open if path.suffix == ".gz" else open
    header = False
    nonempty = False
    with opener(path, "rt", encoding="ascii") as handle:
        for number, line in enumerate(handle, 1):
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if not line[1:].strip():
                    raise ValueError(f"Empty FASTA header: {path}:{number}")
                header = True
            else:
                if not header or not re.fullmatch(r"[A-Za-z*.-]+", line):
                    raise ValueError(f"Invalid FASTA sequence: {path}:{number}")
                nonempty = True
    # Reading to EOF also checks the trailer of compressed FASTA inputs.
    if not header or not nonempty:
        raise ValueError(f"FASTA has no nonempty contig: {path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--genome-list", type=Path,
                        default=Path(__file__).resolve().parent / "inputs" / "genomes_377.txt")
    parser.add_argument("--genome-dir", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=8)
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("--threads must be positive")
    genome_list = args.genome_list.expanduser().resolve()
    genome_dir = args.genome_dir.expanduser().resolve(strict=True)
    output = args.output.expanduser().absolute()
    if output.exists() or output.is_symlink():
        raise FileExistsError(f"Output already exists: {output}. Check prepare-status.json and choose a new output path.")
    output = output.resolve()
    # Native run_sketch and sourmash index construct shell commands internally.
    if not re.fullmatch(r"[A-Za-z0-9_./-]+", str(output)):
        raise ValueError("Output path must contain only letters, digits, _, ., / and -")
    if not genome_dir.is_dir():
        raise NotADirectoryError(genome_dir)
    genomes = genome_list.read_text(encoding="utf-8-sig").splitlines()
    if not genomes or any(not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", name)
                          for name in genomes):
        raise ValueError("Genome list must contain one exact, nonempty genome ID per line")
    duplicates = [name for name, count in Counter(genomes).items() if count > 1]
    if duplicates:
        raise ValueError(f"Duplicate genome IDs: {', '.join(duplicates)}")
    sources = []
    errors = []
    for name in genomes:
        matches = [genome_dir / (name + suffix)
                   for suffix in (".fa", ".fna", ".fasta", ".fa.gz", ".fna.gz", ".fasta.gz")
                   if (genome_dir / (name + suffix)).is_file()]
        if len(matches) != 1:
            errors.append(f"{name}: {'missing' if not matches else 'multiple matches: ' + ', '.join(str(p) for p in matches)}")
        else:
            sources.append(matches[0])
    if errors:
        raise ValueError("Genome FASTA matching failed:\n" + "\n".join(errors))
    if len({path.resolve() for path in sources}) != len(sources):
        raise ValueError("Different genome IDs resolve to the same FASTA file")
    output.mkdir(parents=True)
    receipt = output / "prepare-status.json"
    status = {"state": "running", "stage": "prepare", "total": len(genomes), "verified": 0,
              "current": None, "last_verified": None}
    atomic_json(receipt, status)
    try:
        (output / "genomes").mkdir()
        shutil.copyfile(genome_list, output / "genomes.txt")
        with (output / "genomes.csv").open("x", newline="") as handle:
            writer = csv.writer(handle, lineterminator="\n")
            for name, source in zip(genomes, sources):
                target = output / "genomes" / (name + (".fasta.gz" if source.suffix == ".gz" else ".fasta"))
                status["current"] = name
                shutil.copyfile(source, target)
                validate_fasta(target)
                writer.writerow((name, str(target)))
                status["last_verified"] = name
                status["verified"] += 1
                atomic_json(receipt, status)
        status.update(stage="build", current=None)
        atomic_json(receipt, status)
        with (output / "build-db.log").open("xb") as log:
            subprocess.run([sys.executable, "-m", "tracs", "build-db",
                            "-i", str(output / "genomes.csv"),
                            "-o", str(output / "species_377"),
                            "--ksize", "51", "--scale", "1000", "-t", str(args.threads)],
                           stdout=log, stderr=subprocess.STDOUT, check=True)
        database = output / "species_377.zip"
        status["stage"] = "verify_archive"
        atomic_json(receipt, status)
        with ZipFile(database) as archive:
            members = archive.namelist()
            duplicates = [name for name, count in Counter(members).items() if count > 1]
            expected = {"sourmashDB.sbt.zip", *(name + ".fasta.gz" for name in genomes)}
            missing = expected - set(members)
            extra = set(members) - expected - {"summary.tsv"}
            if duplicates or missing or extra:
                raise ValueError(f"Invalid database members: duplicate={duplicates}, missing={sorted(missing)}, extra={sorted(extra)}")
            damaged = archive.testzip()
            if damaged is not None:
                raise ValueError(f"Database CRC failed: {damaged}")
        status.update(state="complete", stage="verified")
        atomic_json(receipt, status)
    except BaseException as error:
        status.update(state="failed", error=f"{type(error).__name__}: {error}",
                      recovery="Preserve this directory and inspect the failing stage. Retry with a new output path.")
        try:
            atomic_json(receipt, status)
        except Exception as diagnostic:
            error.add_note(f"Cannot record preparation failure: {diagnostic}")
        raise
    print(f"Built {database} with {len(genomes)} reference genomes")


if __name__ == "__main__":
    main()
