# E. coli Variant-Calling Pipeline — Nextflow Rebuild

**Author:** Muhammad Taha Sultan — BS Bioinformatics, Quaid-i-Azam University, Islamabad  
[Website](https://muhammadtahasultan020.github.io) · [GitHub profile](https://github.com/MuhammadTahaSultan020)


A reproducible Nextflow workflow for variant calling in *Escherichia coli*, rebuilt from an original linear bash pipeline into a proper dependency-tracked DAG (Directed Acyclic Graph).

## Overview

This pipeline takes raw paired-end FASTQ sequencing reads and a reference genome, and produces a VCF of called variants (variants-only sites; no QUAL/DP filtering is applied) — with quality control, adapter trimming, alignment, and haploid-aware variant calling along the way.

It mirrors an original bash-script pipeline but is re-engineered using Nextflow for:

- Automatic dependency tracking - each step only runs when its actual upstream inputs are ready, not just in fixed script order
- Per-process isolated Conda environments - no single "kitchen sink" environment; each tool gets exactly the dependencies it needs
- Resumability - Nextflow caches completed steps, so a failed run can resume from the point of failure instead of restarting from scratch
- Parallelism - independent steps (e.g. FastQC and trimming) run concurrently rather than sequentially

## Pipeline Stages (DAG)

```text
FASTQC --+
         +--> (run in parallel, no interdependency)
TRIM ----+
   |
   +--> ALIGN <-- INDEX (bwa index + samtools faidx)
          |
          +--> SORT_INDEX (samtools sort + index)
                 |
                 +--> VARIANT_CALL (bcftools mpileup + call)
```

| Stage | Tool | Purpose |
|---|---|---|
| FASTQC | FastQC | Raw read quality control |
| TRIM | fastp | Adapter/quality trimming |
| INDEX | bwa, samtools | Build alignment index + FASTA index (.fai) for the reference genome |
| ALIGN | bwa mem | Align trimmed reads to the reference genome |
| SORT_INDEX | samtools | Coordinate-sort and index the alignment (BAM) |
| VARIANT_CALL | bcftools | Call variants against the reference (haploid-aware) |

## Data Used

- Reference genome: Escherichia coli K-12 MG1655, NCBI accession NC_000913.3 (4,641,652 bp)
- Sequencing reads: SRA run SRR2584863, real public paired-end Illumina data

## A Real Bug This Pipeline Fixes: Ploidy

bcftools call defaults to diploid genotype calling. E. coli is a haploid bacterium - using the default produces biologically incorrect genotype calls. This pipeline explicitly passes --ploidy 1 to bcftools call to correct for this. This mistake was caught and fixed during the original bash-pipeline build and is preserved correctly here.

## Verified Results

Running this pipeline end-to-end on the data above produces:

- 94.33% primary read mapping rate (samtools flagstat)
- 91.28% properly paired rate
- 34,384 variants called

These results are an exact match to the original bash-pipeline implementation, confirming the Nextflow rebuild is scientifically equivalent, not just structurally different.

## Requirements

- Nextflow (tested on 26.04.6)
- Conda / Miniconda with conda.enabled = true set in nextflow.config
- Java 17 (required by Nextflow)

All bioinformatics tools (FastQC, fastp, bwa, samtools, bcftools) are installed automatically per-process via Conda - no manual environment setup beyond Nextflow + Conda itself.

## Usage

```bash
nextflow run main.nf \
  --reads1 <path_to_R1.fastq> \
  --reads2 <path_to_R2.fastq> \
  --reference <path_to_reference.fasta>
```

Note: the reference FASTA must already be present locally. This pipeline does not currently download SRA reads or reference genomes automatically - inputs are provided as local files via the parameters above.

Outputs are written to results/:

- results/fastqc_raw/ - FastQC reports
- results/trimmed/ - Trimmed FASTQs + fastp reports
- results/index/ - Reference index files (bwa + samtools)
- results/aligned/ - Raw alignment (SAM)
- results/sorted/ - Sorted, indexed alignment (BAM)
- results/variants/ - Final variant calls (VCF)

## Relationship to the Original Pipeline

This project is a direct rebuild of the original [-Ecoli-variant-calling](https://github.com/MuhammadTahaSultan020/-Ecoli-variant-calling) repository, which implemented the same logical pipeline as a linear bash script. This version replaces that with a proper workflow-manager implementation, demonstrating pipeline engineering practices (DAG design, channel-based data flow, per-process environment isolation, resumability) on top of the original bioinformatics logic.

## Known Limitations / Next Steps

- No automated input download (SRA/reference fetching) - inputs must be provided locally
- No aggregated QC report (e.g. MultiQC) yet
- No resource/executor tuning (process.cpus, retry strategies) configured yet
- No containerization (Docker/Singularity) - currently Conda-only

---

Part of the bioinformatics portfolio of **Muhammad Taha Sultan** (BS Bioinformatics, Quaid-i-Azam University, Islamabad). More projects: [https://muhammadtahasultan020.github.io](https://muhammadtahasultan020.github.io) · [github.com/MuhammadTahaSultan020](https://github.com/MuhammadTahaSultan020)
