#!/usr/bin/env python3
"""Gather the taxonomic composition of every read set into ML-ready tables.

Walks <outdir> for classify and blast leaves (metadata.json with
factors.analysis = classify | blast) and reads, per read set (passed, failed):

  source=kraken     <read_set>.kreport  (every classifier writes a Kraken-style report)
                    clade read counts at ranks D K P C O F G S, plus unclassified
  source=bracken_G  <read_set>.bracken_G.tsv  Bracken re-estimated reads per genus
  source=bracken_S  <read_set>.bracken_S.tsv  Bracken re-estimated reads per species
  source=blast      best_hits.tsv + results.tsv  best-hit group per subsampled read
                    (host, algae, bacteria, fungi, ...), plus no_hit

Writes to <outdir>/_summary/:
  compositions_long.parquet / .tsv.gz
      one row per leaf x read_set x source x taxon: combo_id, path, factor columns,
      read_set, source, rank, taxid, name, reads, total_reads, frac
      total_reads = all reads given to the classifier (classified or not), so frac is
      a share of ALL reads for kraken and blast. Bracken has no unclassified line:
      for bracken, total_reads is the kraken total too, so frac is comparable, and
      frac_bracken (Bracken's own fraction_total_reads, share of assigned reads) is kept.
  composition_counts_<source>_<rank>.parquet  (kraken G and S, bracken_G, bracken_S, blast)
      wide count matrix: one row per leaf x read_set (factor columns first, then
      total_reads, then one column per taxon), zeros filled. Counts, not fractions,
      so log-ratio transforms (clr with a pseudocount) can be applied for modelling.
"""
import argparse
import json
import os

import pandas as pd

RANKS = ["D", "K", "P", "C", "O", "F", "G", "S"]
META_COLS = ["combo_id", "path", "read_set", "source", "rank"]


def kreport_rows(path):
    """Kraken-style report -> (rows at standard ranks + unclassified, total reads)."""
    rows, unclassified, root = [], 0, 0
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 6:
                continue
            reads, rank, taxid, name = int(f[1]), f[-3].strip(), f[-2].strip(), f[-1].strip()
            if taxid == "0" or rank == "U":
                unclassified = reads
                rows.append(("U", "0", "unclassified", reads))
            elif taxid == "1":
                root = reads
            elif rank in RANKS:
                rows.append((rank, taxid, name, reads))
    return rows, unclassified + root


def bracken_rows(path):
    df = pd.read_csv(path, sep="\t")
    return [(r.taxonomy_lvl, str(r.taxonomy_id), r.name, int(r.new_est_reads), float(r.fraction_total_reads))
            for r in df.itertuples(index=False)]


def blast_rows(leaf):
    """best_hits.tsv groups per read set, plus no_hit from results.tsv n_queries."""
    out = {}
    res = os.path.join(leaf, "results.tsv")
    nq = {}
    if os.path.exists(res):
        r = pd.read_csv(res, sep="\t", dtype={"value": str})
        for x in r[r.metric == "n_queries"].itertuples(index=False):
            nq[x.read_set] = int(float(x.value))
    hits = os.path.join(leaf, "best_hits.tsv")
    counts = {}
    if os.path.exists(hits) and os.path.getsize(hits) > 0:
        h = pd.read_csv(hits, sep="\t", dtype=str)
        if len(h):
            counts = h.groupby(["read_set", "group"]).size().to_dict()
    for rs in sorted(set(nq) | {k[0] for k in counts}):
        rows = [("group", g, g, int(c)) for (s, g), c in counts.items() if s == rs]
        n = nq.get(rs, sum(r[3] for r in rows))
        rows.append(("group", "no_hit", "no_hit", max(n - sum(r[3] for r in rows), 0)))
        out[rs] = (rows, n)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()

    recs = []
    factor_cols = []
    for root, dirs, files in os.walk(a.outdir):
        dirs[:] = sorted(d for d in dirs if not d.startswith("_"))
        if "metadata.json" not in files:
            continue
        meta = json.load(open(os.path.join(root, "metadata.json")))
        fac = meta.get("factors", {})
        analysis = fac.get("analysis")
        if analysis not in ("classify", "blast"):
            continue
        for k in fac:
            if k not in factor_cols:
                factor_cols.append(k)
        base = {"combo_id": meta["combo_id"], "path": meta["path"], **fac}

        if analysis == "blast":
            for rs, (rows, n) in blast_rows(root).items():
                for rank, taxid, name, reads in rows:
                    recs.append({**base, "read_set": rs, "source": "blast", "rank": rank, "taxid": taxid,
                                 "name": name, "reads": reads, "total_reads": n})
            continue

        for rs in ("passed", "failed"):
            kr = os.path.join(root, f"{rs}.kreport")
            if not os.path.exists(kr):
                continue
            rows, total = kreport_rows(kr)
            for rank, taxid, name, reads in rows:
                recs.append({**base, "read_set": rs, "source": "kraken", "rank": rank, "taxid": taxid,
                             "name": name, "reads": reads, "total_reads": total})
            for lvl in ("G", "S"):
                bt = os.path.join(root, f"{rs}.bracken_{lvl}.tsv")
                if os.path.exists(bt) and os.path.getsize(bt) > 0:
                    for rank, taxid, name, reads, fb in bracken_rows(bt):
                        recs.append({**base, "read_set": rs, "source": f"bracken_{lvl}", "rank": rank,
                                     "taxid": taxid, "name": name, "reads": reads, "total_reads": total,
                                     "frac_bracken": fb})

    if not recs:
        raise SystemExit(f"[compositions] no classify/blast leaves under {a.outdir}")
    df = pd.DataFrame(recs)
    for c in factor_cols:
        df[c] = df[c].fillna("").astype(str)
    df["frac"] = df["reads"] / df["total_reads"].where(df["total_reads"] > 0)
    cols = ["combo_id", "path"] + factor_cols + ["read_set", "source", "rank", "taxid", "name",
                                                  "reads", "total_reads", "frac"]
    if "frac_bracken" in df:
        cols.append("frac_bracken")
    df = df[cols]

    summ = os.path.join(a.outdir, "_summary")
    os.makedirs(summ, exist_ok=True)
    df.to_parquet(os.path.join(summ, "compositions_long.parquet"), index=False)
    df.to_csv(os.path.join(summ, "compositions_long.tsv.gz"), sep="\t", index=False)

    idx = ["combo_id", "path"] + factor_cols + ["read_set", "total_reads"]
    wrote = []
    for source, rank in [("kraken", "G"), ("kraken", "S"), ("bracken_G", "G"), ("bracken_S", "S"), ("blast", "group")]:
        sub = df[(df.source == source) & (df["rank"] == rank)]
        if sub.empty:
            continue
        wide = sub.pivot_table(index=idx, columns="name", values="reads", aggfunc="sum", fill_value=0)
        wide.columns = [str(c) for c in wide.columns]
        wide = wide.reset_index()
        name = f"composition_counts_{source}_{rank}.parquet"
        wide.to_parquet(os.path.join(summ, name), index=False)
        wrote.append(f"{name} ({len(wide)} read sets x {wide.shape[1] - len(idx)} taxa)")

    n_sets = df[["path", "read_set"]].drop_duplicates().shape[0]
    print(f"[compositions] {len(df)} rows, {n_sets} leaf x read_set -> {summ}/compositions_long.parquet")
    for w in wrote:
        print(f"[compositions]   {w}")


if __name__ == "__main__":
    main()
