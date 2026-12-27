#!/usr/bin/env python3
"""Generate the tiny synthetic test dataset in tests/data/.

Reference: first 30,000 bp of E. coli B REL606 (NC_012967.1), passed as an
argument so this script stays self-contained. Reads: deterministic simulated
150 bp paired-end reads (~30x) from a copy carrying 5 planted SNPs, so the
pipeline must call variants at those positions. This data is synthetic and
only exercises the workflow mechanics in CI; it is not biological evidence.

Usage: python3 tests/make_test_data.py <REL606.fasta>
"""
import gzip
import random
import sys
from pathlib import Path

OUT = Path(__file__).parent / "data"
REF_LEN = 30_000
PLANTED = [3_000, 9_000, 15_000, 21_000, 27_000]  # 0-based positions
COMP = str.maketrans("ACGTN", "TGCAN")


def main():
    seq = []
    with open(sys.argv[1]) as fh:
        for line in fh:
            if not line.startswith(">"):
                seq.append(line.strip())
    ref = "".join(seq)[:REF_LEN]
    assert len(ref) == REF_LEN

    mutant = list(ref)
    for pos in PLANTED:
        mutant[pos] = {"A": "C", "C": "G", "G": "T", "T": "A"}[ref[pos]]
    mutant = "".join(mutant)

    OUT.mkdir(parents=True, exist_ok=True)
    with open(OUT / "test_reference.fasta", "w") as fh:
        fh.write(">test_reference REL606 NC_012967.1 first 30000 bp (CI fixture)\n")
        for i in range(0, REF_LEN, 80):
            fh.write(ref[i:i + 80] + "\n")
    with open(OUT / "planted_variants.txt", "w") as fh:
        fh.write("# 1-based positions of planted SNPs in test_reference.fasta\n")
        for pos in PLANTED:
            fh.write(f"{pos + 1}\t{ref[pos]}>{mutant[pos]}\n")

    rng = random.Random(42)
    n_pairs = 3_000  # 3000 pairs x 300 bp / 30 kb = 30x
    with gzip.open(OUT / "test_R1.fastq.gz", "wt") as r1, \
         gzip.open(OUT / "test_R2.fastq.gz", "wt") as r2:
        for i in range(n_pairs):
            start = rng.randrange(0, REF_LEN - 450)
            frag = mutant[start:start + 450]
            read1 = frag[:150]
            read2 = frag[-150:].translate(COMP)[::-1]
            r1.write(f"@sim{i}/1\n{read1}\n+\n{'I' * 150}\n")
            r2.write(f"@sim{i}/2\n{read2}\n+\n{'I' * 150}\n")
    print(f"Wrote test data to {OUT} ({n_pairs} read pairs, {len(PLANTED)} planted SNPs)")


if __name__ == "__main__":
    main()
