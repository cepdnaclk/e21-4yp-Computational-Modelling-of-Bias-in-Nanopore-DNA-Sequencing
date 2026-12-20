#!/usr/bin/env python3
"""Summarise competitive minimap2 PAFs from host_check_rhodophyta.sh.

Reference headers are 'accession|group|label|original_id'. For each read set (one PAF + the read file with
the same stem), each read's best primary alignment (most matching bases) with block >= --min-block and
identity (matches / block) >= --min-ident is counted toward its genome and group.

Writes to --out:
  by_group.tsv   read_set, group, reads, frac_reads, aligned_bases, frac_bases
  by_genome.tsv  read_set, group, accession, label, reads, frac_reads, median_identity, aligned_bases
  per_read.tsv   read_set, read_id, read_len, group, accession, identity, block
"""
import argparse
import gzip
import os
import statistics
from collections import defaultdict


def read_lengths(path):
    """{read_id: length} for FASTQ(.gz) or FASTA."""
    op = gzip.open if path.endswith(".gz") else open
    lens = {}
    with op(path, "rt") as fh:
        first = fh.read(1)
        fh.seek(0)
        if first == "@":
            for i, line in enumerate(fh):
                if i % 4 == 0:
                    rid = line[1:].split()[0]
                elif i % 4 == 1:
                    lens[rid] = len(line.rstrip("\n"))
        else:
            rid = None
            for line in fh:
                if line.startswith(">"):
                    rid = line[1:].split()[0]
                    lens[rid] = 0
                elif rid:
                    lens[rid] += len(line.strip())
    return lens


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--paf-dir", required=True)
    ap.add_argument("--reads-dir", required=True)
    ap.add_argument("--genomes", required=True, help="genomes.tsv: accession, group, label, path")
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-block", type=int, default=200)
    ap.add_argument("--min-ident", type=float, default=0.80)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    groups = sorted({l.split("\t")[1] for l in open(a.genomes) if l.strip()})
    reads_files = {f.split(".")[0]: os.path.join(a.reads_dir, f) for f in os.listdir(a.reads_dir)
                   if f.endswith((".fastq.gz", ".fa"))}

    g_out = open(os.path.join(a.out, "by_group.tsv"), "w")
    s_out = open(os.path.join(a.out, "by_genome.tsv"), "w")
    r_out = open(os.path.join(a.out, "per_read.tsv"), "w")
    g_out.write("read_set\tgroup\treads\tfrac_reads\taligned_bases\tfrac_bases\n")
    s_out.write("read_set\tgroup\taccession\tlabel\treads\tfrac_reads\tmedian_identity\taligned_bases\n")
    r_out.write("read_set\tread_id\tread_len\tgroup\taccession\tidentity\tblock\n")

    for paf in sorted(f for f in os.listdir(a.paf_dir) if f.endswith(".paf")):
        rs = paf[:-4]
        lens = read_lengths(reads_files[rs])
        n_reads, n_bases = len(lens), sum(lens.values())
        best = {}
        with open(os.path.join(a.paf_dir, paf)) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) < 12 or "tp:A:S" in line:
                    continue
                matches, block = int(f[9]), int(f[10])
                if block < a.min_block or matches / block < a.min_ident:
                    continue
                q = f[0]
                if q not in best or matches > best[q][0]:
                    best[q] = (matches, block, int(f[3]) - int(f[2]), f[5])
        per_g = defaultdict(lambda: [0, 0])
        per_s = defaultdict(lambda: [0, 0, []])
        for q, (m, block, qaln, tname) in best.items():
            acc, grp, lab = tname.split("|")[:3]
            per_g[grp][0] += 1
            per_g[grp][1] += qaln
            per_s[(grp, acc, lab)][0] += 1
            per_s[(grp, acc, lab)][1] += qaln
            per_s[(grp, acc, lab)][2].append(m / block)
            r_out.write(f"{rs}\t{q}\t{lens.get(q, '')}\t{grp}\t{acc}\t{m / block:.4f}\t{block}\n")
        unmapped = n_reads - len(best)
        for grp in groups + ["unmapped"]:
            c, b = per_g.get(grp, [0, 0]) if grp != "unmapped" else [unmapped, n_bases - sum(v[1] for v in per_g.values())]
            g_out.write(f"{rs}\t{grp}\t{c}\t{c / n_reads if n_reads else 0:.5f}\t{b}\t{b / n_bases if n_bases else 0:.5f}\n")
        for (grp, acc, lab), (c, b, ids) in sorted(per_s.items(), key=lambda x: -x[1][0]):
            s_out.write(f"{rs}\t{grp}\t{acc}\t{lab}\t{c}\t{c / n_reads:.5f}\t{statistics.median(ids):.4f}\t{b}\n")
        print(f"[host_check] {rs}: {n_reads} reads, {len(best)} mapped; "
              + ", ".join(f"{g} {per_g[g][0]} ({per_g[g][0] / n_reads:.2%})" for g in sorted(per_g, key=lambda g: -per_g[g][0])))
    for fh in (g_out, s_out, r_out):
        fh.close()


if __name__ == "__main__":
    main()
