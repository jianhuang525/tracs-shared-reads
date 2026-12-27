# TRACS Shared Reads Optimization Architecture and Verification Guide

This document describes the shared-read alignment architecture, routing invariants, log metrics, and output equivalence checks implemented in the current source tree. See [README](../README.md) for installation and batch execution.

## Eliminating Redundant Input Passes

When a metagenomic sample matches *N* candidate reference genomes, launching *N* separate per-reference alignments opens, decompresses, and parses the same paired-end FASTQ files *N* times. TRACS Shared Reads reads R1 and R2 in streaming batches inside a single mapper process and reuses each parsed read batch across all active candidate references. Each candidate reference retains its own `minimap2` index and alignment scoring, and a read pair can be dispatched to multiple references whenever seeds match.

| Pipeline stage | Per-reference execution | Shared-reads execution |
| --- | --- | --- |
| Candidate screening | Select candidate references per sample | Sourmash containment screening selects all matching candidates prior to dispatch |
| Paired-end FASTQ I/O | One full sequential pass per candidate reference | One sequential pass across the shared alignment run in streaming batches |
| Minimizer sketching | Recomputed independently during each reference run | Computed once per read fragment and shared across parameter-compatible indices |
| Read-pair routing | Every reference scans all read fragments | Exact index-key hits route complete paired-end fragments to candidate references |
| Alignment output | Text SAM formatting followed by SAM-to-BAM conversion | Direct binary BAM record emission via sharded background writer threads |
| Base-count transport | Text pileup formatting followed by Python text parsing | Compressed pileup archive retained while binary counts transfer via anonymous `memfd` |

For a sample with 100 screened candidate references, the alignment stage reduces paired-end FASTQ traversal from 100 sequential passes to 1 pass. Running sample-level Sourmash screening from raw FASTQ adds 1 sequential screening pass, yielding 2 full FASTQ passes in total. Here one pass denotes reading an R1/R2 file pair sequentially from start to end. Separate screening jobs, retries, or independently launched reference panels incur their own passes. Reductions in FASTQ input passes or candidate fragment-reference combinations must never be reported as wall-clock speedup multipliers without matched end-to-end timing benchmarks.

## Paired-End Fragment Routing Workflow

~~~mermaid
flowchart TD
    A["Paired-end FASTQ"] --> B["Sample-level Sourmash screening"]
    B --> C["Build independent minimap2 index per candidate reference"]
    A --> D["Stream paired-end fragments in batches"]
    C --> E{"Compatible sketch parameters?"}
    E -->|Yes| F["Build minimizer-key to reference posting table"]
    D --> G["Compute shared fragment minimizers once"]
    G --> H["Collect matching references and deduplicate per fragment"]
    F --> H
    H --> I["Dispatch complete paired-end fragment to each hit reference"]
    E -->|No| J["Dispatch full batch to incompatible reference"]
    D --> J
    I --> K["Independent per-reference alignment scoring"]
    J --> K
    K --> L["Sharded direct BAM writing and coordinate sort"]
    L --> M["htsbox pileup and structured allele counting"]
    M --> N["Compressed pileup archive"]
    M --> O["Anonymous memfd count matrix"]
    O --> P["Native TRACS Dirichlet-multinomial posteriors and FASTA"]
~~~

## Shared and Reference-Specific Components

**Candidate selection and fragment routing.** [reference_selection.py](../reference_selection.py) validates and orders candidate references from Sourmash gather containment fractions. [routing.c](../routing.c) and [shared_paired.c](../shared_paired.c) index exact minimizer keys across active candidate references, including high-frequency keys accepted by `mm_idx_get`. Multiple seed hits from the same paired-end fragment to the same reference are deduplicated so each fragment is evaluated at most once per reference, while multi-reference hits dispatch the complete paired-end fragment to every matching reference. Seed hits act strictly as an exact candidate filter, leaving final alignment coordinates, CIGAR strings, paired-end orientation flags, and mapping qualities to each reference's independent `minimap2` index.

**Parameter compatibility and paired-end boundaries.** `shared_sketch_compatible` verifies minimizer *k*, window width *w*, homopolymer compression flags, low-complexity thresholds, paired-end orientation settings, and maximum query length across indices. Any reference whose index parameters differ receives the full unscreened fragment batch and computes its own seeds independently. `shared_compact_step` preserves pre-validated paired-end segment boundaries and original fragment identifiers so subsetting never merges unrelated reads that share read names.

**Direct BAM emission and structured memory counting.** [structured_bam.h](../structured_bam.h) serializes binary BAM alignment records directly (preserving all 11 standard SAM fields alongside `NM` and rounded `de` divergence filter tags) through asynchronous writer queues decoupled from alignment worker threads, although slow storage can still induce backpressure wait time. [counts_sink.h](../counts_sink.h) and [counts_io.py](../counts_io.py) stream `(L, 4)` float64 allele-count arrays from `htsbox pileup` into Python via an anonymous Linux `memfd` descriptor without holding full FASTQ datasets in memory. [tracs_shared.py](../tracs_shared.py) supports both `structured` and `native` counting modes and verifies SHA-256 digests of upstream TRACS v1.1.4 modules before binding in-process hooks.

## Interpreting mapper.log Metrics

| Field | Definition |
| --- | --- |
| `input_passes`, `batches` | Number of complete sequential passes over the input FASTQ pair and number of streamed in-memory chunks. Higher batch counts reflect chunked streaming within a single pass. |
| `references`, `records` | Number of candidate reference indices loaded by the mapper and total FASTQ read records parsed (two records per paired-end fragment). |
| `possible_combinations` | Sum over batches of `(paired fragments in batch × active candidate references)`. |
| `candidate_combinations`, `candidate_rate` | Number of `(fragment, reference)` pairs routed to alignment after exact minimizer screening, and its ratio to `possible_combinations`. This routing ratio measures pre-alignment candidate dispatch and differs from the final mapped-read rate. |
| `route_init_seconds`, `route_seconds` | Elapsed time spent building the minimizer posting table and querying/dispatching fragments. Routing gains diminish when candidate genomes share a large fraction of minimizer keys. |
| `read_seconds`, `sketch_seconds`, `map_seconds` | Component timings for FASTQ reading, shared minimizer extraction, and per-reference alignment. |
| `writer_elapsed_sum_seconds`, `queue_wait_seconds` | Cumulative elapsed time across sharded BAM writer threads and producer queue backpressure wait time. Parallel thread sums overlap in wall time and must not be added directly to estimate total runtime. |
| `wall_seconds` | Actual wall-clock duration of the shared mapper invocation. End-to-end pipeline comparisons must additionally include Sourmash screening, BAM sorting, `htsbox` pileup/counting, and posterior estimation. |

Holding multi-reference indices and minimizer posting tables requires RAM, and running multiple sample jobs concurrently multiplies peak memory usage. Benchmarks comparing per-reference and shared-reads execution should hold constant the input reads, screened candidate list, tool versions, total CPU threads, compression settings, and storage medium, reporting both wall-clock runtime and peak resident memory.

## Verifying Output Equivalence

1. Confirm candidate reference lists and per-reference alignment parameters first, then compare aligned BAM records per reference on identical inputs, checking paired-end SAM flags, 1-based positions, strand orientation, CIGAR strings, mapping qualities, `NM`, and `de` filter behavior. Comparing total read counts alone can miss cross-reference dispatch errors.
2. Verify decompressed `*_pileup.txt.gz` text and `(L, 4)` allele-count arrays across dimensions, coordinate order, and numerical values. Binary differences between gzip streams at different compression levels do not alter decompressed scientific data.
3. Compare `*_posterior_counts_ref_*.csv.gz`, consensus `*_posterior_counts_ref_*.fasta` sequences, and low-coverage skip behavior against native TRACS v1.1.4, distinguishing expected coverage-threshold omissions from execution failures.
4. Report wall-clock speedup factors only after confirming output equivalence and dividing identically scoped native baseline wall time by shared-reads wall time on the same hardware. When only shared-reads logs are available, report measured FASTQ input passes, `candidate_rate`, and observed elapsed times directly.

Prior delivery audits confirmed output equivalence on controlled inputs. The present documentation consolidates current source verification and run-log schemas without repeating historical performance trials, and timings from earlier experimental prototypes should not be used as benchmarks for v1.0.0.
