#!/usr/bin/env python3
"""Tabulate minimap2 hits of reads against the green-algal organelle panel (host identification).

Input: PAF from `minimap2 -cx map-ont --secondary=no green_organelles.fa reads...` and the
panel table green_organelles.tsv (accession taxid genome length organism title, no header).
Keeps primary hits with an aligned block >= --min-block bp and identity >= --min-ident,
one best hit per read (longest block, then identity).

Writes:
  host_id_hits.tsv     one row per read: read, accession, organism, genus, genome, block, identity, mapq
  host_id_species.tsv  reads per organism x genome (chloroplast / mitochondrion), best first
  host_id_genus.tsv    reads per genus
"""
import argparse
import collections

import pandas as pd


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--paf", required=True)
    ap.add_argument("--panel", required=True, help="green_organelles.tsv")
    ap.add_argument("--n-reads", type=int, required=True, help="reads searched (for shares)")
    ap.add_argument("--min-block", type=int, default=200)
    ap.add_argument("--min-ident", type=float, default=0.80)
    ap.add_argument("--prefix", default="host_id")
    a = ap.parse_args()

    panel = {}
    with open(a.panel) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 5:
                panel[f[0]] = (f[4], f[2])          # organism, genome type

    best = {}
    with open(a.paf) as fh:
        for line in fh:
            f = line.split("\t")
            if len(f) < 12:
                continue
            tp = next((x for x in f[12:] if x.startswith("tp:A:")), "tp:A:P")
            if tp != "tp:A:P":
                continue
            matches, block, mapq = int(f[9]), int(f[10]), int(f[11])
            ident = matches / block if block else 0.0
            if block < a.min_block or ident < a.min_ident:
                continue
            key = (block, ident)
            if f[0] not in best or key > best[f[0]][0]:
                acc = f[5].split()[0]
                best[f[0]] = (key, acc, mapq)

    rows = []
    for read, ((block, ident), acc, mapq) in best.items():
        org, genome = panel.get(acc, panel.get(acc.split(".")[0], ("unknown", "unknown")))
        rows.append({"read": read, "accession": acc, "organism": org, "genus": org.split()[0],
                     "genome": genome, "block": block, "identity": round(ident, 4), "mapq": mapq})
    hits = pd.DataFrame(rows, columns=["read", "accession", "organism", "genus", "genome", "block", "identity", "mapq"])
    hits.to_csv(f"{a.prefix}_hits.tsv", sep="\t", index=False)

    for level, cols in (("species", ["organism", "genome"]), ("genus", ["genus"])):
        if hits.empty:
            t = pd.DataFrame(columns=cols + ["reads", "share_of_searched", "median_identity"])
        else:
            t = (hits.groupby(cols).agg(reads=("read", "size"), median_identity=("identity", "median"))
                 .reset_index().sort_values("reads", ascending=False))
            t["share_of_searched"] = t["reads"] / a.n_reads
        t.to_csv(f"{a.prefix}_{level}.tsv", sep="\t", index=False)

    print(f"[host_id] {len(hits)} of {a.n_reads} reads hit the panel "
          f"(block >= {a.min_block} bp, identity >= {a.min_ident})")
    if not hits.empty:
        top = collections.Counter(hits.organism).most_common(10)
        for org, n in top:
            print(f"[host_id]   {n:6d}  {org}")


if __name__ == "__main__":
    main()
