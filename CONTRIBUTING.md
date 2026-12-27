# Contributing

Issues and pull requests are welcome.

- Run `bash tests/run_test.sh` before submitting (needs Nextflow, Java 17+,
  and fastqc/fastp/bwa/samtools/bcftools on PATH). It runs the full workflow
  on tiny synthetic data and checks that all 5 planted SNPs are recovered
  and that missing inputs fail loudly.
- Keep tool versions pinned in the `conda` directives in `main.nf`; if you
  bump a version, rerun the verified dataset and update the README numbers
  and committed evidence from the new run — do not edit numbers by hand.
- Do not commit `work/`, `results/` run outputs, or raw reads (see
  `.gitignore`); only the small evidence files under `evidence/` are tracked.
