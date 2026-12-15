#!/usr/bin/env python3
"""Length-stratified read subsample for a broad first-pass check (core_nt BLAST).

    stratified_subsample.py --in pass.fq --label pass --n 2500 --out sub.fa [--min-len 200]
                            [--max-len 10000] [--strata 5] [--seed 1]

Reads shorter than --min-len are dropped. The rest are split into --strata
equal-count length bins (quantiles) and the same number of reads is drawn at
random from each bin, so long and short reads are equally represented.
Reads longer than --max-len are truncated to their first --max-len bases (keeps
BLAST time bounded; a genus call needs far less than 10 kb). Output is FASTA with
headers ">read_id label=<label> len=<original length> stratum=<i>".
"""
import argparse
import random


def read_fastq(path):
    with open(path) as f:
        while True:
            h = f.readline()
            if not h:
                return
            s = f.readline().rstrip("\n")
            f.readline()
            f.readline()
            yield h[1:].split()[0], s


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="inp", required=True)
    ap.add_argument("--label", required=True)
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-len", type=int, default=200)
    ap.add_argument("--max-len", type=int, default=10000)
    ap.add_argument("--strata", type=int, default=5)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()

    reads = sorted((r for r in read_fastq(a.inp) if len(r[1]) >= a.min_len), key=lambda r: len(r[1]))
    rng = random.Random(a.seed)
    per = a.n // a.strata
    k = len(reads)
    with open(a.out, "w") as out:
        for i in range(a.strata):
            stratum = reads[i * k // a.strata:(i + 1) * k // a.strata]
            for rid, seq in rng.sample(stratum, min(per, len(stratum))):
                out.write(f">{rid} label={a.label} len={len(seq)} stratum={i + 1}\n{seq[:a.max_len]}\n")
            lo, hi = len(stratum[0][1]), len(stratum[-1][1])
            print(f"{a.label}\tstratum {i + 1}\t{lo}-{hi} bp\t{len(stratum)} reads\tsampled {min(per, len(stratum))}")


if __name__ == "__main__":
    main()
