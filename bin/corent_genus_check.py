#!/usr/bin/env python3
"""Genus-level check of a reference list against a core_nt BLAST first pass.

    corent_genus_check.py --blast blast.tsv --query sub.fa --kraken kraken.out \
        --taxonomy DIR --taxa bin/refset_taxa.tsv --taxa bin/refset_taxa_extra.tsv \
        --out DIR [--min-frac 0.005] [--rel-bits 0.95] [--min-qcov 50]

blast.tsv: -outfmt '6 qseqid saccver pident length qlen slen evalue bitscore staxids qcovhsp'
kraken.out: kraken2 --output of the same reads (column 3 = taxid).

Per read, BLAST hits with bitscore >= rel_bits * best are reduced to their lowest
common ancestor (LCA); the read gets that LCA's genus, or a higher rank if the hits
span several genera. A read whose best hit covers < min_qcov % of the (truncated)
read is "weak" and not counted as classified. Kraken2 taxids are reduced to genus
the same way, so both methods are compared on the same reads at the same rank.

Writes to --out:
  per_read.tsv     read, label, length, blast genus/rank/name, kraken genus
  genus_table.tsv  genus, % of classified reads (blast pass/fail, kraken pass/fail), in-list flag
  decision.tsv     every genus >= min_frac in either method/read set, with the decision
  summary.txt      headline numbers
"""
import argparse
import collections
import os


def load_taxonomy(d):
    parent, rank, name = {}, {}, {}
    with open(os.path.join(d, "nodes.dmp")) as f:
        for line in f:
            p = line.split("\t|\t")
            t = int(p[0]); parent[t] = int(p[1]); rank[t] = p[2]
    with open(os.path.join(d, "names.dmp")) as f:
        for line in f:
            p = line.rstrip("\t|\n").split("\t|\t")
            if p[3] == "scientific name":
                name[int(p[0])] = p[1]
    merged = {}
    if os.path.exists(os.path.join(d, "merged.dmp")):
        with open(os.path.join(d, "merged.dmp")) as f:
            for line in f:
                p = line.rstrip("\t|\n").split("\t|\t")
                merged[int(p[0])] = int(p[1])
    return parent, rank, name, merged


class Tax:
    def __init__(self, d):
        self.parent, self.rank, self.name, self.merged = load_taxonomy(d)
        self._lin = {}

    def fix(self, t):
        t = self.merged.get(t, t)
        return t if t in self.parent else None

    def lineage(self, t):
        if t in self._lin:
            return self._lin[t]
        out, x = [], t
        while True:
            out.append(x)
            p = self.parent[x]
            if p == x:
                break
            x = p
        self._lin[t] = out[::-1]
        return self._lin[t]

    def lca(self, taxa):
        lins = [self.lineage(t) for t in taxa]
        out = None
        for nodes in zip(*lins):
            if all(n == nodes[0] for n in nodes):
                out = nodes[0]
            else:
                break
        return out

    def at_rank(self, t, r):
        for x in self.lineage(t):
            if self.rank[x] == r:
                return x
        return None

    def domain(self, t):
        for x in self.lineage(t):
            if self.rank[x] in ("superkingdom", "domain"):
                return self.name.get(x, "")
        return ""


def taxa_list(paths, tax):
    """genus names (and taxids) in the reference lists; an entry may be a genus, a species or a taxid."""
    names_to_id = collections.defaultdict(list)
    for t, n in tax.name.items():
        names_to_id[n].append(t)
    genera = {}
    for p in paths:
        with open(p) as f:
            for line in f:
                if not line.strip() or line.startswith("#"):
                    continue
                group, taxon = line.rstrip("\n").split("\t")[:2]
                ids = [int(taxon)] if taxon.isdigit() else names_to_id.get(taxon, [])
                for t in ids:
                    g = tax.at_rank(t, "genus")
                    if g:
                        genera[g] = (os.path.basename(p), group)
    return genera


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--blast", required=True)
    ap.add_argument("--query", required=True)
    ap.add_argument("--kraken", required=True)
    ap.add_argument("--taxonomy", required=True)
    ap.add_argument("--taxa", action="append", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-frac", type=float, default=0.005)
    ap.add_argument("--rel-bits", type=float, default=0.95)
    ap.add_argument("--min-qcov", type=float, default=50)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    tax = Tax(a.taxonomy)

    reads = {}
    with open(a.query) as f:
        for line in f:
            if line.startswith(">"):
                p = line[1:].split()
                kv = dict(x.split("=") for x in p[1:])
                reads[p[0]] = (kv["label"], int(kv["len"]))

    hits = collections.defaultdict(list)
    with open(a.blast) as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            hits[p[0]].append((float(p[7]), float(p[9]), float(p[2]), p[8]))

    blast_call = {}
    for r, h in hits.items():
        best = max(x[0] for x in h)
        top = [x for x in h if x[0] >= a.rel_bits * best]
        if max(x[1] for x in top) < a.min_qcov:
            blast_call[r] = ("weak", None)
            continue
        ids = set()
        for x in top:
            for t in x[3].split(";"):
                if t.isdigit() and int(t) > 0:
                    t2 = tax.fix(int(t))
                    if t2:
                        ids.add(t2)
        if not ids:
            blast_call[r] = ("notax", None)
            continue
        l = tax.lca(ids)
        blast_call[r] = ("ok", l)

    kraken_call = {}
    with open(a.kraken) as f:
        for line in f:
            p = line.split("\t")
            t = tax.fix(int(p[2])) if p[0] == "C" else None
            kraken_call[p[1]] = t

    def genus_of(t):
        if t is None:
            return None
        g = tax.at_rank(t, "genus")
        return g if g else -t   # negative: classified above genus

    counts = {k: collections.Counter() for k in ("blast_pass", "blast_fail", "kraken_pass", "kraken_fail")}
    n_class = collections.Counter()
    n_reads = collections.Counter(lab for lab, _ in reads.values())
    status = collections.Counter()
    agree = collections.Counter()
    with open(os.path.join(a.out, "per_read.tsv"), "w") as out:
        out.write("read\tlabel\tlength\tblast_status\tblast_lca\tblast_lca_rank\tblast_genus\tkraken_genus\tdomain\n")
        for r, (lab, ln) in reads.items():
            st, l = blast_call.get(r, ("nohit", None))
            status[(lab, st)] += 1
            bg = genus_of(l) if st == "ok" else None
            kg = genus_of(kraken_call.get(r))
            if bg is not None:
                n_class[f"blast_{lab}"] += 1
                counts[f"blast_{lab}"][bg] += 1
            if kg is not None:
                n_class[f"kraken_{lab}"] += 1
                counts[f"kraken_{lab}"][kg] += 1
            if bg is not None and bg > 0 and kg is not None and kg > 0:
                agree["both_genus"] += 1
                agree["same_genus"] += bg == kg
            out.write("\t".join(map(str, [r, lab, ln, st, tax.name.get(l, "") if l else "",
                                          tax.rank.get(l, "") if l else "",
                                          tax.name.get(bg, "") if bg and bg > 0 else "",
                                          tax.name.get(kg, "") if kg and kg > 0 else "",
                                          tax.domain(l) if l else ""])) + "\n")

    inlist = taxa_list(a.taxa, tax)
    genera = set()
    for c in counts.values():
        genera |= {g for g in c if g > 0}
    frac = lambda k, g: counts[k][g] / n_class[k] if n_class[k] else 0.0
    rows = []
    for g in genera:
        f = {k: frac(k, g) for k in counts}
        src = inlist.get(g, ("", ""))
        rows.append((g, tax.name.get(g, str(g)), tax.domain(g), f, src))
    rows.sort(key=lambda r: -max(r[3]["blast_pass"], r[3]["blast_fail"]))
    with open(os.path.join(a.out, "genus_table.tsv"), "w") as out:
        out.write("genus_taxid\tgenus\tdomain\tblast_pass_pct\tblast_fail_pct\tkraken_pass_pct\tkraken_fail_pct\tin_list\tlist_group\n")
        for g, n, dom, f, src in rows:
            out.write(f"{g}\t{n}\t{dom}\t" + "\t".join(f"{100 * f[k]:.2f}" for k in
                      ("blast_pass", "blast_fail", "kraken_pass", "kraken_fail")) + f"\t{src[0]}\t{src[1]}\n")

    with open(os.path.join(a.out, "decision.tsv"), "w") as out:
        out.write("genus\tdomain\tblast_max_pct\tkraken_max_pct\tin_list\tdecision\n")
        for g, n, dom, f, src in rows:
            b = max(f["blast_pass"], f["blast_fail"]); k = max(f["kraken_pass"], f["kraken_fail"])
            if b < a.min_frac and k < a.min_frac and not src[0]:
                continue
            if b >= a.min_frac and k >= a.min_frac:
                d = "confirmed (both)"
            elif b >= a.min_frac:
                d = "core_nt only: add"
            elif k >= a.min_frac:
                d = "Kraken2 only: not confirmed by core_nt"
            else:
                d = "in list, below threshold in both"
            out.write(f"{n}\t{dom}\t{100 * b:.2f}\t{100 * k:.2f}\t{src[0]}\t{d}\n")

    with open(os.path.join(a.out, "summary.txt"), "w") as out:
        for lab in ("pass", "fail"):
            out.write(f"{lab}: {n_reads[lab]} reads; blast " + ", ".join(
                f"{s}={status[(lab, s)]}" for s in ("ok", "weak", "notax", "nohit")) +
                f"; blast classified to any rank {status[(lab, 'ok')]}, to genus {sum(v for g, v in counts['blast_' + lab].items() if g > 0)}"
                f"; kraken classified {n_class['kraken_' + lab]}\n")
        out.write(f"reads with a genus from both: {agree['both_genus']}, same genus: {agree['same_genus']}\n")
    print(open(os.path.join(a.out, "summary.txt")).read())


if __name__ == "__main__":
    main()
