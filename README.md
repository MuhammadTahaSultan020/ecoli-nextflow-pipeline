# E. coli Variant-Calling Pipeline — Nextflow

[![CI](https://github.com/MuhammadTahaSultan020/ecoli-nextflow-pipeline/actions/workflows/ci.yml/badge.svg)](https://github.com/MuhammadTahaSultan020/ecoli-nextflow-pipeline/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

**Author:** Muhammad Taha Sultan — BS Bioinformatics, Quaid-i-Azam University, Islamabad
[Website](https://muhammadtahasultan020.github.io) · [GitHub profile](https://github.com/MuhammadTahaSultan020) · [ORCID](https://orcid.org/0009-0004-8849-6334)

A reproducible Nextflow DSL2 workflow for haploid *E. coli* variant calling:
FastQC → fastp → BWA-MEM → bcftools (`--ploidy 1`) → QUAL/depth filtering →
alignment/variant statistics. Rebuilt from my original
[bash pipeline](https://github.com/MuhammadTahaSultan020/-Ecoli-variant-calling)
into a dependency-tracked DAG with per-process pinned conda environments,
resumability, and loud input validation.

## Verified results

Rerun end-to-end in December 2026 (Nextflow 26.10.9, `-profile micromamba`,
all 7 processes succeeded) on:

- **Reads:** SRR2584863 — clone REL7179B, generation 15,000 of the Lenski
  long-term evolution experiment, paired-end 2×150 bp, 1,553,259 read pairs
- **Reference:** its ancestor, *E. coli* B str. **REL606**, NC_012967.1
  (RefSeq GCF_000017985.1, 4,629,812 bp)

| Metric | Value | Evidence in `evidence/` |
|---|---|---|
| Reads kept after fastp | 2,602,652 of 3,106,518 (83.8%), Q30 81.6% → 89.1% | `fastp_report.json` |
| Primary reads mapped | 99.996% (2,602,557 / 2,602,652; flagstat rounds to 100.00%) | `flagstat.txt` |
| Properly paired | 98.28% | `flagstat.txt` |
| Chromosome covered / mean depth | 99.85% / 80.2× | `coverage.txt` |
| Raw haploid variant records | 30 (24 SNPs, 6 indels) | `variants.raw.vcf.gz`, `variants.raw.stats.txt` |
| Filtered (QUAL ≥ 30, depth ≥ 10) | **27** (21 SNPs, 6 indels) | `variants.filtered.vcf.gz`, `variants.filtered.stats.txt` |

The filtered variant set and flagstat are **identical** to the bash
pipeline's REL606 rerun (checked by direct diff), so the Nextflow rebuild
is scientifically equivalent, not just structurally different.

### What changed from the earlier version

Earlier versions of both projects aligned REL7179B to *E. coli* K-12 MG1655
and reported 94.33% mapping / 91.28% properly paired / 34,384 variants.
Those numbers described a cross-strain comparison (REL7179B is an *E. coli*
B lineage) with no variant filtering, and the INDEX process originally
emitted the reference FASTA itself, causing a staging name collision
downstream. All three issues are fixed: REL606 reference, a real
`FILTER_VARIANTS` step, INDEX emitting index files only, and the rerun
above with committed evidence.

## Pipeline DAG

```text
FASTQC ────────────────────────────── (QC only, runs in parallel)
TRIM ───┐
INDEX ──┼──> ALIGN ──> VARIANT_CALL ──> FILTER_VARIANTS ──┐
        │        │                                         ├──> STATS
        └────────┴─────────────────────────────────────────┘
```

| Process | Tool (pinned) | Purpose |
|---|---|---|
| FASTQC | FastQC 0.13.0 | Raw-read quality control (HTML reports) |
| TRIM | fastp 1.4.0 | Adapter/quality trimming (defaults) |
| INDEX | BWA 0.7.19, samtools 1.25 | BWA index + `.fai` for the reference |
| ALIGN | BWA-MEM 0.7.19, samtools 1.25 | Align, coordinate-sort, index (piped, no intermediate SAM) |
| VARIANT_CALL | bcftools 1.25 | Haploid calling (`--ploidy 1`), bgzipped + indexed VCF |
| FILTER_VARIANTS | bcftools 1.25 | Keep QUAL ≥ 30 and depth ≥ 10 (`--min_qual`, `--min_depth`) |
| STATS | samtools/bcftools 1.25 | flagstat, coverage, `bcftools stats` for raw + filtered VCFs |

Tool versions are pinned in each process's `conda` directive in `main.nf`
to the exact versions used for the verified run. bcftools defaults to
diploid calling; `--ploidy 1` is explicit because *E. coli* is haploid.

## Usage

Requirements: Nextflow (verified on 26.10.9; manifest requires ≥ 26.04.6),
Java 17+, and conda or micromamba for the per-process environments.

```bash
# conda on PATH:
nextflow run main.nf \
  --reads1 SRR2584863_1.fastq.gz \
  --reads2 SRR2584863_2.fastq.gz \
  --reference REL606.fasta

# micromamba instead of conda:
nextflow run main.nf -profile micromamba \
  --reads1 SRR2584863_1.fastq.gz \
  --reads2 SRR2584863_2.fastq.gz \
  --reference REL606.fasta

# tools already installed on PATH (skip conda env creation):
nextflow run main.nf -profile local --reads1 ... --reads2 ... --reference ...
```

Optional parameters: `--outdir` (default `results`), `--min_qual`
(default 30), `--min_depth` (default 10).

Inputs are validated before anything runs: missing parameters print usage
and abort, and non-existent files abort via `checkIfExists` — the pipeline
cannot silently "succeed" with no outputs. Both behaviours are exercised
by the test script below. Inputs are local files; this pipeline does not
download reads or references (the companion bash pipeline does, with MD5
verification).

Outputs under `--outdir`: `fastqc_raw/`, `trimmed/` (fastp reports),
`index/`, `aligned/` (sorted BAM + index), `variants/` (raw + filtered
VCF.gz + indexes), `stats/` (flagstat, coverage, bcftools stats).

## Tests

```bash
bash tests/run_test.sh
```

Runs the full workflow on tiny synthetic data in `tests/data/` (first
30 kb of REL606 with 5 planted SNPs, ~30× simulated reads; regenerate with
`tests/make_test_data.py`), asserts all 5 planted SNPs are recovered in the
filtered VCF, and asserts that a missing input file fails the run. The same
test runs in CI on every push. The synthetic data exercises workflow
mechanics only — it is not biological evidence.

## Repository structure

```text
main.nf               DSL2 workflow (7 processes, pinned conda directives)
nextflow.config       Profiles: micromamba / local / test; manifest
evidence/             Committed evidence from the verified REL606 run
                      (flagstat, coverage, bcftools stats, VCF.gz, fastp JSON)
tests/                Synthetic planted-SNP test data + end-to-end test
.github/workflows/    CI running the smoke test
```

## Limitations

- SNP/small-indel calling only (bcftools pileup): no structural variants or
  IS-element insertions.
- No duplicate marking, no MultiQC aggregation, no container profile yet
  (conda/micromamba or local tools only).
- Single-sample workflow; no joint calling.

---

Part of the bioinformatics portfolio of **Muhammad Taha Sultan** (BS
Bioinformatics, Quaid-i-Azam University, Islamabad). More projects:
[https://muhammadtahasultan020.github.io](https://muhammadtahasultan020.github.io) ·
[github.com/MuhammadTahaSultan020](https://github.com/MuhammadTahaSultan020)
