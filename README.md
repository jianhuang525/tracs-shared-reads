# TRACS Shared Reads (v1.0.0)

[Optimization Architecture, Routing Workflow, Mapper Log Reference, and Verification Guide](docs/optimization.md)

TRACS Shared Reads accelerates multi-reference metagenomic strain alignment for [TRACS](https://github.com/gtonkinhill/tracs) (v1.1.4) by sharing paired-end FASTQ decompression, read parsing, and minimizer sketching across candidate references while preserving each reference genome's independent index and alignment parameters. Exact minimizer seed hits dispatch complete paired-end read fragments to matching candidate references and emit structured binary BAM streams directly. An instrumented `htsbox` counting kernel transfers base-count matrices to Python through an anonymous memory file (`memfd`), and verified upstream TRACS routines fit Dirichlet-multinomial priors and compute posterior allele counts and consensus FASTA sequences while archiving compressed pileup outputs.

The workflow example below builds a native TRACS reference database from a user-supplied genome panel (illustrated with 377 reference genomes) and runs sample-level Sourmash containment screening for each sample. Every candidate reference identified by Sourmash for a sample enters shared alignment without artificial candidate truncation. Sourmash screening and shared alignment each traverse the paired-end FASTQ inputs in a single sequential pass, keeping FASTQ parsing independent of the number of candidate references.

For the original 1.0.0 release, output equivalence against native TRACS v1.1.4 was verified on controlled inputs across per-reference BAM alignment records, decompressed pileup archives, raw allele-count matrices, posterior count CSVs, and consensus FASTA files. That validation also covered offline installation, database indexing, automated screening, and batch execution. The subsequent reliability fixes have separate offline regression checks below. Fast gzip compression lowers CPU overhead during post-processing while keeping decompressed scientific contents unchanged. Actual wall-clock runtime and memory footprint depend on screened candidate counts, sequencing depth, alignment rates, and host concurrency. The commands below illustrate a 596-sample server batch.

Run the commands below on a Linux server after exporting absolute paths for `TRACS_PROJECT`, `GENOME_DIR`, `SAMPLE_METADATA`, and `READS_DIR` in the active shell with an existing `tracs` Conda environment. Required dependencies are Linux, Python 3.11+, NumPy, SciPy, Sourmash, TRACS v1.1.4, minimap2 (exact build 2.30-r1287 or 2.31-r1302), samtools, htsbox, gzip, a C compiler, and GNU Make. Bundled upstream source tarballs and licenses are provided under `vendor/` for offline compilation.

## 1. Extract the software package

From the repository root, run `git archive --format=zip --prefix=tracs-shared-reads/ -o tracs-shared-reads.zip HEAD` to create a portable source archive. Reference genome identifiers are study-specific inputs and are excluded from the repository. Before building a reference database, create `software/tracs-shared-reads/inputs/genomes_377.txt` with one exact genome identifier per line.

Upload `tracs-shared-reads.zip` to `$TRACS_PROJECT` and extract it into `software/tracs-shared-reads` (which must be a new path). Installation reuses the active `tracs` Conda environment, verifies upstream TRACS source checksums, and compiles the shared mapper and counting tool offline.

```bash
cd "$TRACS_PROJECT" &&
conda activate tracs &&
python - <<'PY'
from pathlib import Path
import zipfile

output = Path("software/tracs-shared-reads")
if output.exists() or output.is_symlink():
    raise FileExistsError(f"Installation directory already exists: {output}")
Path("software").mkdir(exist_ok=True)
with zipfile.ZipFile("tracs-shared-reads.zip") as archive:
    for member in archive.infolist():
        path = Path(member.filename)
        if path.is_absolute() or ".." in path.parts or not path.parts or path.parts[0] != "tracs-shared-reads":
            raise ValueError(f"Unexpected archive member: {member.filename}")
    archive.extractall("software")
PY
```

## 2. Compile offline components

```bash
cd "$TRACS_PROJECT" &&
conda activate tracs &&
(cd software/tracs-shared-reads && sha256sum --quiet -c SHA256SUMS) &&
bash software/tracs-shared-reads/install.sh
```

Run the offline reinstallation block below only if `install.sh` reports a missing TRACS package or a core source SHA-256 mismatch. Skip directly to Step 3 after a successful build. Reinstalling replaces TRACS inside the active `tracs` Conda environment, so ensure no active jobs are using the environment beforehand. This offline command builds strictly from the bundled `vendor/tracs-v1.1.4.tar.gz` archive without network downloads and requires existing Python build packages, a C++ compiler, Boost headers, and zlib headers.

```bash
cd "$TRACS_PROJECT" &&
conda activate tracs &&
python -m pip install --no-index --no-deps --no-build-isolation --force-reinstall \
    software/tracs-shared-reads/vendor/tracs-v1.1.4.tar.gz &&
bash software/tracs-shared-reads/install.sh
```

## 3. Build the reference database in the background

The file `inputs/genomes_377.txt` lists exact reference genome IDs. The helper matches each FASTA in `$GENOME_DIR`, checks for duplicates, missing files, and malformed sequences, copies validated assemblies, and invokes native `tracs build-db` with `k = 51` and `scale = 1000`. The target directory `reference_377` must be a new path. Thread count is forwarded to `tracs build-db`, where certain internal indexing stages remain single-process.

```bash
cd "$TRACS_PROJECT" &&
conda activate tracs &&
test ! -e reference_377 && test ! -L reference_377 &&
mkdir reference_377.run && {
    nohup bash -c '
        python software/tracs-shared-reads/prepare_references.py \
            --genome-list software/tracs-shared-reads/inputs/genomes_377.txt \
            --genome-dir "$GENOME_DIR" \
            --output "$TRACS_PROJECT"/reference_377 \
            --threads 8
        result=$?
        printf "%s\n" "$result" > reference_377.run/exit.code.tmp &&
        mv reference_377.run/exit.code.tmp reference_377.run/exit.code
        exit "$result"
    ' > reference_377.run/launch.log 2>&1 < /dev/null &
    printf '%s\n' "$!" > reference_377.run/pid
}
```

## 4. Check database build status

The preparation receipt records the stage, progress and last verified entry. Only a completed receipt and a zero exit code indicate success. A running receipt without a live process may indicate an interrupted attempt. Retain failed directories for diagnosis and use a fresh output path for a retry.

An exclusive .run directory keeps the PID, log and exit status together. A second launch using the same paths stops before redirecting any files. Preserve both the work directory and its matching .run directory when retrying with new paths.

The outer wrapper writes `reference_377.run/launch.log` while native database indexing logs to `reference_377/build-db.log`. Upon completion, `reference_377.run/exit.code` equals `0` and the verified archive is written to `reference_377/species_377.zip`.

```bash
cd "$TRACS_PROJECT"
cat reference_377.run/pid
cat reference_377/prepare-status.json
tail -n 20 reference_377.run/launch.log
tail -n 20 reference_377/build-db.log
if [ -f reference_377.run/exit.code ]; then
    cat reference_377.run/exit.code
    ls -lh reference_377/species_377.zip
fi
```

## 5. Prepare the sample input manifest

Read sample IDs from the first whitespace-delimited column of `SAMPLE_METADATA` and write a tab-separated `samples.tsv` manifest with columns `sample`, `r1`, and `r2`. The snippet below validates 596 unique sample IDs and verifies that both paired-end FASTQ files exist and are non-empty before creating the manifest exclusively.

```bash
cd "$TRACS_PROJECT" &&
conda activate tracs &&
python - <<'PY'
import csv
from pathlib import Path
import re
import os

samples = [line.split()[0] for line in Path(
    os.environ["SAMPLE_METADATA"]
).read_text(encoding="utf-8-sig").splitlines() if line.strip()]
if len(samples) != 596 or len(set(samples)) != 596:
    raise ValueError("metadata.txt must contain exactly 596 unique sample IDs")
if any(not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", sample) for sample in samples):
    raise ValueError("Invalid sample ID in metadata.txt")

rows = []
missing = []
for sample in samples:
    r1 = Path(f"{os.environ['READS_DIR']}/{sample}/{sample}_R1_kneaddata_paired_1.fastq.gz")
    r2 = Path(f"{os.environ['READS_DIR']}/{sample}/{sample}_R1_kneaddata_paired_2.fastq.gz")
    for path in (r1, r2):
        if not path.is_file() or path.stat().st_size == 0:
            missing.append(str(path))
    rows.append((sample, str(r1), str(r2)))
if missing:
    raise FileNotFoundError("Missing or empty FASTQ files:\n" + "\n".join(missing))

with Path("software/tracs-shared-reads/inputs/samples.tsv").open("x", newline="", encoding="utf-8") as handle:
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(("sample", "r1", "r2"))
    writer.writerows(rows)
print("Wrote 596 samples to software/tracs-shared-reads/inputs/samples.tsv")
PY
```

## 6. Run batch alignment and post-processing

Launch batch processing after confirming `reference_377.run/exit.code` equals `0`. The output path `shared_reads` must be a new directory. This configuration runs 5 concurrent samples with 32 threads and 4 parallel reference post-processing workers per sample. Concurrent sample workers hold their own candidate reference indices in memory, so size `--jobs` according to total system RAM. Each sample performs fresh Sourmash screening followed by shared alignment, structured `memfd` allele counting, fast gzip compression, and `--keep-all` retention.

```bash
cd "$TRACS_PROJECT" &&
conda activate tracs &&
test "$(cat reference_377.run/exit.code)" = 0 &&
python -c 'import json, sys; sys.exit(json.load(open("reference_377/prepare-status.json"))["state"] != "complete")' &&
test -f reference_377/species_377.zip &&
test ! -e shared_reads && test ! -L shared_reads &&
mkdir shared_reads.run && {
    nohup bash -c '
        python software/tracs-shared-reads/run_samples.py \
            --samples "$TRACS_PROJECT"/software/tracs-shared-reads/inputs/samples.tsv \
            --database "$TRACS_PROJECT"/reference_377/species_377.zip \
            --output "$TRACS_PROJECT"/shared_reads \
            --jobs 5 \
            --threads 32 \
            --reference-jobs 4
        result=$?
        printf "%s\n" "$result" > shared_reads.run/exit.code.tmp &&
        mv shared_reads.run/exit.code.tmp shared_reads.run/exit.code
        exit "$result"
    ' > shared_reads.run/launch.log 2>&1 < /dev/null &
    printf '%s\n' "$!" > shared_reads.run/pid
}
```

## 7. Monitor progress and collect outputs

```bash
cd "$TRACS_PROJECT"
cat shared_reads.run/pid
tail -n 20 shared_reads.run/launch.log
python - <<'PY'
from collections import Counter
import csv
import json
from pathlib import Path

with Path("shared_reads/status.tsv").open(newline="") as handle:
    states = Counter(row["state"] for row in csv.DictReader(handle, delimiter="\t"))
for state, count in sorted(states.items()):
    print(f"{state}\t{count}")
print("Batch state:", json.loads(Path("shared_reads/run_identity.json").read_text())["state"])
PY
if [ -f shared_reads.run/exit.code ]; then
    cat shared_reads.run/exit.code
fi
```

When the batch finishes cleanly, `run_identity.json` reports `complete`, all samples in `shared_reads/status.tsv` show `complete`, and `shared_reads.run/exit.code` contains `0`. Per-sample wrapper logs are stored at `shared_reads/logs/<sample>.log`, while detailed mapper and per-reference timing profiles reside under `logs/` inside each sample's work directory. Both `run.pid` and `run_identity.json` persist after completion for provenance auditing.

The sample directory under `shared_reads/align_work/<sample>/` holds the results. The runner writes `align.computed`, creates and verifies the `align_out/<sample>` link, then publishes `align.complete`. The batch checks both records, the link destination, and output names and sizes. Keep the work directory in place. This requires a filesystem supporting symbolic and hard links. Size checks cannot detect a same-size content change.

Batch locks live in `align_locks/`, and per-reference worker logs are in `logs/workers/` within each sample directory. The terminal state and `exit_code` in `run_identity.json` share one decision. A launch error identifies the affected sample in `launch_failed_sample`.

Computation errors leave `failure.txt`. If computation succeeded but publication failed, check `progress.log`. The `recover-link` command accepts `--sample`, `--work-dir` and `--output` for the original paths. It checks the new computation record and files before restoring the link or completion marker. It does not rerun computation, replace an unrelated link, rewrite an old batch status, or accept older records missing the publication details.

Intermediate per-reference BAM shards and temporary reference FASTA copies are cleaned up after each reference succeeds, retaining compressed pileups, posterior count CSVs, consensus FASTA files, Sourmash hit tables, and provenance manifests.

Output filenames match native TRACS conventions (`*_pileup.txt.gz`, `*_posterior_counts_ref_*.csv.gz`, `*_posterior_counts_ref_*.fasta`, and `*_sourmash_hits.csv`). Low-coverage references may omit posterior counts or FASTA outputs under native TRACS thresholds. Pass the `align_out/<sample>/` directories to downstream `tracs combine` and `tracs distance`.

## Offline regression checks

Run `python -B -m unittest discover -s tests` from the repository root on Linux with Python 3.11.4 or newer, NumPy, a C compiler, GNU-compatible linker, pthreads and zlib headers and library. Set `CC` if your compiler has a different name. The preparation and runner checks use temporary files and simulated child processes. Native tests cover exact index reads, paired boundaries, worker startup failures, input errors and file finalization in both bundled versions where applicable. No project reads are required. These checks do not establish end-to-end numerical equivalence.

## License

Original code in this repository is released under the MIT License (`LICENSE`). Bundled upstream source archives for `minimap2`, `zlib`, `htsbox`, `htslib`, and `TRACS` retain their respective upstream licenses and copyright notices.
