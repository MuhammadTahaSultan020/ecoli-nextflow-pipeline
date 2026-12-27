#!/usr/bin/env bash
# End-to-end smoke test on the tiny synthetic dataset in tests/data/.
# Requires nextflow + fastqc/fastp/bwa/samtools/bcftools on PATH
# (profile 'test' disables per-process conda creation).
set -euo pipefail
cd "$(dirname "$0")/.."

rm -rf test_results work .nextflow*
nextflow run main.nf -profile test \
  --reads1 tests/data/test_R1.fastq.gz \
  --reads2 tests/data/test_R2.fastq.gz \
  --reference tests/data/test_reference.fasta

test -s test_results/variants/variants.filtered.vcf.gz
test -s test_results/stats/flagstat.txt

# All 5 planted SNPs must be recovered in the filtered VCF.
for pos in 3001 9001 15001 21001 27001; do
  bcftools view -H test_results/variants/variants.filtered.vcf.gz \
    | awk -v p="$pos" '$2 == p {found=1} END {exit !found}' \
    || { echo "FAIL: planted SNP at $pos not called" >&2; exit 1; }
done

# Input validation must fail loudly on a missing file.
if nextflow run main.nf -profile test \
     --reads1 tests/data/does_not_exist.fastq.gz \
     --reads2 tests/data/test_R2.fastq.gz \
     --reference tests/data/test_reference.fasta 2>/dev/null; then
  echo "FAIL: pipeline accepted a missing input file" >&2
  exit 1
fi

echo "Nextflow smoke test passed (5/5 planted SNPs, missing-input check OK)."
