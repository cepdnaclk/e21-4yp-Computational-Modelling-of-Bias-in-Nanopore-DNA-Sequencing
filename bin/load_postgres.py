#!/usr/bin/env python3
"""Load the pipeline outputs tree into the PostgreSQL schema in db/schema.sql.

Usage:
  load_postgres.py --outdir ~/dna_data/FYP/outputs [--dsn "service=fyp"] [--skip-read-tables]

Connection: --dsn (libpq string), default "service=fyp" (~/.pg_service.conf + ~/.pgpass).
What is loaded (schema fyp):
  fast5_file, raw_read  from <outdir>/_shared/inventory/{inventory.csv,raw_reads.tsv.gz}
  run                   from <outdir>/_runs/*/run_info.yaml + trace.tsv
  node, metric          from every metadata.json + results.tsv
  basecall_read, qc_read  reads_table.tsv.gz of basecall / qc nodes
  host_read             host_reads.tsv.gz of host_map leaves
  read_taxon            kraken2 <read_set>.out.gz of classify leaves
  blast_hit             best_hits.tsv of blast leaves
  composition           kreport / Bracken / BLAST groups of classify and blast leaves
                        (same rules as bin/collect_compositions.py)
Re-running is safe: each node is replaced in its own transaction (delete, then COPY),
so a node that changed on disk is reloaded and nothing is counted twice.
"""
import argparse
import csv
import glob
import gzip
import io
import json
import os
import sys

import psycopg

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from collect_compositions import blast_rows, bracken_rows, kreport_rows  # noqa: E402

NUM_FACTORS = {"minq": float, "keep": float, "minlen": int, "confidence": float}
TEXT_FACTORS = ["basecaller", "model", "trim", "qfilter", "analysis", "aligner", "host_ref",
                "classifier", "refdb", "blast_tool"]
READ_TABLES = ("basecall_read", "qc_read", "host_read", "read_taxon", "blast_hit")


def num(v):
    try:
        f = float(v)
        return f if f == f else None
    except (TypeError, ValueError):
        return None


def copy_rows(cur, table, cols, rows):
    rows = list(rows)
    if not rows:
        return 0
    with cur.copy(f"COPY fyp.{table} ({', '.join(cols)}) FROM STDIN") as cp:
        for r in rows:
            cp.write_row(r)
    return len(rows)


def tsv(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def load_inventory(conn, outdir):
    inv = os.path.join(outdir, "_shared", "inventory")
    if not os.path.exists(os.path.join(inv, "inventory.csv")):
        print("[load] no _shared/inventory: skipping fast5_file / raw_read")
        return
    with conn.transaction(), conn.cursor() as cur:
        cur.execute("DELETE FROM fyp.raw_read; DELETE FROM fyp.fast5_file;")
        cols = ["fast5_file", "minknow_class", "n_reads", "size_bytes", "flow_cell_id", "flow_cell_product_code",
                "sequencing_kit", "sample_id", "run_id", "exp_start_time", "minknow_version", "path"]
        with open(os.path.join(inv, "inventory.csv")) as fh:
            n = copy_rows(cur, "fast5_file", cols, ([r.get(c) or None for c in cols] for r in csv.DictReader(fh)))
        rcols = ["read_id", "fast5_file", "minknow_class", "channel", "mux", "start_time_s", "duration_s", "end_reason"]
        m = copy_rows(cur, "raw_read", rcols, ([r.get(c) or None for c in rcols]
                                                for r in tsv(os.path.join(inv, "raw_reads.tsv.gz"))))
    print(f"[load] inventory: {n} FAST5 files, {m} raw reads")


def load_runs(conn, outdir):
    rows = []
    for info in sorted(glob.glob(os.path.join(outdir, "_runs", "*", "run_info.yaml"))):
        d = {}
        for line in open(info):
            if ":" in line:
                k, v = line.split(":", 1)
                d[k.strip()] = v.strip()
        n_tasks = n_failed = None
        trace = os.path.join(os.path.dirname(info), "trace.tsv")
        if os.path.exists(trace):
            st = [r.get("status") for r in tsv(trace)]
            n_tasks, n_failed = len(st), sum(s == "FAILED" for s in st)
        rows.append([d.get("run_id"), d.get("started_utc"), d.get("finished_utc"), d.get("git_commit"),
                     d.get("git_dirty"), d.get("nextflow"), n_tasks, n_failed])
    with conn.transaction(), conn.cursor() as cur:
        cur.execute("DELETE FROM fyp.run")
        copy_rows(cur, "run", ["run_id", "started_utc", "finished_utc", "git_commit", "git_dirty", "nextflow",
                               "n_tasks", "n_failed"], rows)
    print(f"[load] runs: {len(rows)}")


def load_node(conn, root, meta, read_tables):
    f = meta.get("factors", {})
    cid = meta["combo_id"]
    stage = meta["stage"]
    counts = {}
    with conn.transaction(), conn.cursor() as cur:
        cur.execute("DELETE FROM fyp.node WHERE combo_id = %s OR path = %s", (cid, meta["path"]))  # cascades
        vals = [cid, meta["path"], stage, meta.get("parent_path") or None]
        vals += [f.get(k) or None for k in ("basecaller", "model", "trim", "qfilter")]
        vals += [NUM_FACTORS[k](f[k]) if f.get(k) not in (None, "") else None for k in ("minq", "keep", "minlen")]
        vals += [f.get(k) or None for k in ("analysis", "aligner", "host_ref", "classifier", "refdb")]
        vals += [float(f["confidence"]) if f.get("confidence") not in (None, "") else None, f.get("blast_tool") or None]
        vals += [json.dumps(f), json.dumps(meta.get("params", {})), json.dumps(meta.get("tools", {})),
                 meta.get("command"), json.dumps(meta.get("outputs", {})), meta.get("created_utc") or None]
        cur.execute("INSERT INTO fyp.node VALUES (" + ", ".join(["%s"] * len(vals)) + ")", vals)

        res = os.path.join(root, "results.tsv")
        if os.path.exists(res):
            seen = {}
            for r in tsv(res):
                seen[(r["read_set"], r["metric"])] = [cid, r["read_set"], r["metric"], num(r["value"]), r["value"]]
            counts["metric"] = copy_rows(cur, "metric", ["combo_id", "read_set", "metric", "value_num", "value_text"],
                                         seen.values())

        rt = os.path.join(root, "reads_table.tsv.gz")
        if read_tables and os.path.exists(rt) and stage in ("basecall", "qc"):
            if stage == "basecall":
                counts["basecall_read"] = copy_rows(cur, "basecall_read", ["combo_id", "read_id", "length", "mean_q", "gc"],
                    ([cid, r["read_id"], r["length"], r["mean_q"] or None, r["gc"] or None] for r in tsv(rt)))
            else:
                counts["qc_read"] = copy_rows(cur, "qc_read", ["combo_id", "read_id", "length", "mean_q", "gc", "qc_class"],
                    ([cid, r["read_id"], r["length"], r["mean_q"] or None, r["gc"] or None, r.get("qc_class")]
                     for r in tsv(rt)))

        hr = os.path.join(root, "host_reads.tsv.gz")
        if read_tables and os.path.exists(hr):
            counts["host_read"] = copy_rows(cur, "host_read",
                ["combo_id", "read_set", "read_id", "length", "mapped", "mapq", "ref"],
                ([cid, r["read_set"], r["read_id"], r["length"] or None, r["mapped"] == "1",
                  r["mapq"] or None, r["ref"] or None] for r in tsv(hr)))

        if f.get("analysis") == "classify":
            comp = []
            for rs in ("passed", "failed"):
                kr = os.path.join(root, f"{rs}.kreport")
                if os.path.exists(kr):
                    rows, total = kreport_rows(kr)
                    comp += [[cid, rs, "kraken", rk, tx, nm, n, total, n / total if total else None, None]
                             for rk, tx, nm, n in rows]
                for lvl in ("G", "S"):
                    bt = os.path.join(root, f"{rs}.bracken_{lvl}.tsv")
                    if os.path.exists(bt) and os.path.getsize(bt) > 0 and os.path.exists(kr):
                        comp += [[cid, rs, f"bracken_{lvl}", rk, tx, nm, n, total, n / total if total else None, fb]
                                 for rk, tx, nm, n, fb in bracken_rows(bt)]
                out = os.path.join(root, f"{rs}.out.gz")
                if read_tables and f.get("classifier") == "kraken2" and os.path.exists(out):
                    def kraken_reads(p=out, s=rs):
                        with gzip.open(p, "rt") as fh:
                            for line in fh:
                                x = line.split("\t", 3)
                                if len(x) >= 3:
                                    yield [cid, s, x[1], x[0] == "C", int(x[2])]
                    counts["read_taxon"] = counts.get("read_taxon", 0) + copy_rows(
                        cur, "read_taxon", ["combo_id", "read_set", "read_id", "classified", "taxid"], kraken_reads())
            counts["composition"] = copy_rows(cur, "composition", ["combo_id", "read_set", "source", "rank", "taxid",
                                              "name", "reads", "total_reads", "frac", "frac_bracken"], comp)

        if f.get("analysis") == "blast":
            comp = []
            for rs, (rows, n) in blast_rows(root).items():
                comp += [[cid, rs, "blast", rk, tx, nm, c, n, c / n if n else None, None] for rk, tx, nm, c in rows]
            counts["composition"] = copy_rows(cur, "composition", ["combo_id", "read_set", "source", "rank", "taxid",
                                              "name", "reads", "total_reads", "frac", "frac_bracken"], comp)
            bh = os.path.join(root, "best_hits.tsv")
            if read_tables and os.path.exists(bh) and os.path.getsize(bh) > 0:
                counts["blast_hit"] = copy_rows(cur, "blast_hit", ["combo_id", "read_set", "read_id", "grp", "subject", "score"],
                    ([cid, r["read_set"], r["read_id"], r["group"], r["subject"], num(r["score"])] for r in tsv(bh)))
    return counts


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--dsn", default="service=fyp")
    ap.add_argument("--skip-read-tables", action="store_true",
                    help="load nodes, metrics and compositions only (no per-read tables)")
    a = ap.parse_args()
    outdir = os.path.abspath(os.path.expanduser(a.outdir))

    with psycopg.connect(a.dsn) as conn:
        load_inventory(conn, outdir)
        load_runs(conn, outdir)
        total, n_nodes = {}, 0
        # parents before children (node rows are independent, but this keeps the log readable)
        for root, dirs, files in os.walk(outdir):
            dirs[:] = sorted(d for d in dirs if not d.startswith("_"))
            if "metadata.json" not in files:
                continue
            meta = json.load(open(os.path.join(root, "metadata.json")))
            for k, v in load_node(conn, root, meta, not a.skip_read_tables).items():
                total[k] = total.get(k, 0) + v
            n_nodes += 1
        print(f"[load] nodes: {n_nodes}")
        for k, v in sorted(total.items()):
            print(f"[load]   {k}: {v} rows")
        with conn.cursor() as cur:
            cur.execute("ANALYZE")


if __name__ == "__main__":
    main()
