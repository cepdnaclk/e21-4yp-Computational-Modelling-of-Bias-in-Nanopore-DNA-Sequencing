#!/usr/bin/env python3
"""Classify and rank Nanopore mock community datasets found in NCBI SRA.

Used by bin/find_mock_datasets.sh (see docs/mock_community_dataset_guide.pdf).

  prefilter  runinfo.csv -> experiments.txt: runs that look like a mock community
             (organism "synthetic metagenome", or a mock / standard keyword in the
             sample or library name), so the slower metadata fetch stays small
  rank       runinfo.csv + experiment.tsv + sample_attributes.tsv [+ ena_files.tsv]
             -> runs.tsv (one row per run) and candidates.tsv (one row per
             BioProject x mock product), scored against the success criteria

Mock type (the most important column):
  dna    known DNA composition: the DNA was mixed by the manufacturer
         (ZymoBIOMICS D6305/D6306/D6311/D6322/D6323, ATCC MSA-1000..1003, BEI HM-276D/HM-277D)
         -> no DNA extraction bias; first choice
  cells  known cell composition: whole cells, the lab extracted the DNA
         (ZymoBIOMICS D6300/D6310/D6331, ATCC MSA-2002/2003/2006)
         -> extraction bias is mixed into the result; fallback only
  unknown no product name found: read the paper / metadata by hand
"""
import argparse
import csv
import re
import sys

import pandas as pd

# Product names -> (type, product). DNA products first: "Microbial Community DNA Standard"
# must not be read as the cell product "Microbial Community Standard".
PRODUCTS = [
    (r"D6305|D6306|community\s*DNA\s*standard", "dna", "Zymo D6305/D6306 DNA standard (even)"),
    (r"D6311|log\s*distribution\s*DNA|DNA\s*standard\s*II", "dna", "Zymo D6311 DNA standard (log)"),
    (r"D6322|D6323|HMW\s*DNA|high\s*molecular\s*weight\s*DNA|zymo[_\s-]*hmw", "dna", "Zymo D6322/D6323 HMW DNA standard"),
    (r"MSA[-_\s]?100[0-3]", "dna", "ATCC MSA-1000..1003 genomic DNA mix"),
    (r"HM[-_\s]?27[67]D", "dna", "BEI HM-276D/HM-277D genomic DNA (mock B)"),
    (r"genomic\s*DNA\s*mix|gDNA\s*mix|DNA\s*mock", "dna", "genomic DNA mix (check product)"),
    (r"D6331|gut\s*microbiome\s*standard", "cells", "Zymo D6331 gut microbiome standard (cells)"),
    (r"D6310|log\s*distribution", "cells", "Zymo D6310 log standard (cells)"),
    (r"D6300|microbial\s*community\s*standard|zymobiomics|zymo[-_\s]*(even|log)", "cells", "Zymo D6300 community standard (cells)"),
    (r"MSA[-_\s]?200[236]", "cells", "ATCC MSA-2002/2003/2006 whole cells"),
]
CHEMISTRY = [
    (r"R10\.4\.1|FLO-(?:MIN|PRO)114|e8\.2|LSK114|Q20\+", "R10.4.1"),
    (r"R10\.3|FLO-(?:MIN|PRO)111", "R10.3"),
    (r"R9\.4\.1|R9\.4|FLO-MIN106|FLO-PRO002|FLO-FLG001|r941|LSK109|LSK110|LSK108|RAD004", "R9.4.1"),
]
KIT = r"(?:SQK-)?(LSK1(?:08|09|10|12|14)|RAD004|RBK004|RBK110|RBK114|NBD114|LSK109|ULK001|PCS109|RPB004)"
BASECALLER = r"(guppy[\s_-]*v?\d+(?:\.\d+)*|dorado[\s_-]*v?\d+(?:\.\d+)*|albacore[\s_-]*v?\d+(?:\.\d+)*)"
MOCK_WORDS = r"mock|zymo|community\s*standard|MSA-\d{4}|HM-27\dD|D63\d\d|synthetic\s*community|\beven\b|\blog\b|staggered"


def text_of(row, cols):
    return " ".join(str(row.get(c, "")) for c in cols if pd.notna(row.get(c, "")))


def first_match(patterns, text):
    for pat, *out in patterns:
        if re.search(pat, text, re.I):
            return out
    return None


def load_runinfo(path):
    d = pd.read_csv(path, dtype=str, on_bad_lines="skip")
    d = d[d["Run"].notna() & (d["Run"] != "Run")].drop_duplicates("Run")
    for c in ("spots", "bases", "avgLength"):
        d[c] = pd.to_numeric(d[c], errors="coerce")
    return d


def prefilter(a):
    d = load_runinfo(a.runinfo)
    names = d[["SampleName", "LibraryName", "ScientificName"]].fillna("").agg(" ".join, axis=1)
    keep = (d["ScientificName"] == "synthetic metagenome") | names.str.contains(MOCK_WORDS, case=False, regex=True)
    keep &= d["LibraryStrategy"].fillna("").str.upper().isin(["WGS", "OTHER"])
    sel = d[keep]
    sel["Experiment"].drop_duplicates().to_csv(a.out, index=False, header=False)
    print(f"prefilter: {len(d)} runs -> {len(sel)} runs, {sel['Experiment'].nunique()} experiments, "
          f"{sel['BioProject'].nunique()} BioProjects", file=sys.stderr)


def load_attributes(path):
    """sample_attributes.tsv: Experiment <tab> tag=value <tab> tag=value ..."""
    attrs = {}
    try:
        with open(path) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if f and f[0]:
                    attrs[f[0]] = "; ".join(x for x in f[1:] if x and x != "-")
    except FileNotFoundError:
        pass
    return attrs


def rank(a):
    d = load_runinfo(a.runinfo)
    exp_cols = ["Experiment", "exp_title", "study_title", "study_abstract", "design", "library_protocol",
                "instrument", "sample_acc", "sample_title"]
    e = pd.read_csv(a.experiments, sep="\t", names=exp_cols, dtype=str, quoting=csv.QUOTE_NONE).drop_duplicates("Experiment")
    attrs = load_attributes(a.attributes)
    e["sample_attributes"] = e["Experiment"].map(attrs).fillna("")
    d = d.merge(e, on="Experiment", how="inner")
    if a.ena:
        try:
            f = pd.read_csv(a.ena, sep="\t", dtype=str).rename(columns={"run_accession": "Run"})
            f = f.groupby("Run").agg(lambda x: ";".join(sorted(set(v for v in x.dropna() if v)))).reset_index()
            d = d.merge(f[["Run", "submitted_format", "submitted_ftp"]], on="Run", how="left")
        except (FileNotFoundError, pd.errors.EmptyDataError, KeyError):
            pass
    for c in ("submitted_format", "submitted_ftp"):
        if c not in d:
            d[c] = ""
    d[["submitted_format", "submitted_ftp"]] = d[["submitted_format", "submitted_ftp"]].fillna("")

    name_cols = ["SampleName", "LibraryName", "exp_title", "sample_title", "sample_attributes",
                 "study_title", "design", "library_protocol"]
    all_cols = name_cols + ["study_abstract", "submitted_ftp"]
    rows = []
    for _, r in d.iterrows():
        names, every = text_of(r, name_cols), text_of(r, all_cols)
        prod = first_match(PRODUCTS, names) or first_match(PRODUCTS, every)
        chem = first_match(CHEMISTRY, every)
        kit = re.search(KIT, every, re.I)
        bc = re.search(BASECALLER, every, re.I)
        raw = "OXFORDNANOPORE_NATIVE" in r["submitted_format"] or bool(
            re.search(r"\.fast5|\.pod5|signal\.tar|rawdata", r["submitted_ftp"], re.I))
        # names and titles only: the BioSample attribute "host" (often "not applicable") is not a host spike
        host = re.search(r"\bhuman\b|hela|host|spike|plant|seaweed|alga",
                         text_of(r, ["SampleName", "LibraryName", "exp_title", "sample_title"]), re.I)
        rows.append({
            "mock_type": prod[0] if prod else "unknown",
            "product": prod[1] if prod else "",
            "chemistry": chem[0] if chem else "",
            "kit": kit.group(1).upper() if kit else "",
            "basecaller": bc.group(1) if bc else "",
            "raw_signal": "yes" if raw else "",
            "host_or_spike": host.group(0).lower() if host else "",
        })
    d = pd.concat([d.reset_index(drop=True), pd.DataFrame(rows)], axis=1)

    # ---- score (success criteria, guide section 6) -------------------------------
    s = pd.Series(0, index=d.index)
    s += d["mock_type"].map({"dna": 40, "cells": 15, "unknown": 0})
    s += d["chemistry"].map({"R9.4.1": 20, "R10.3": 5, "R10.4.1": 5}).fillna(0)
    s += d["kit"].isin(["LSK109", "LSK110"]) * 5
    s += (d["raw_signal"] == "yes") * 15
    s += (d["bases"] >= 1e9) * 5 + (d["spots"] >= 50_000) * 5
    s += (d["LibrarySelection"].fillna("").str.upper() == "RANDOM") * 3
    s += (d["basecaller"] != "") * 2
    s -= (d["LibraryStrategy"].fillna("").str.upper() != "WGS") * 20
    d["score"] = s
    keep = ["score", "mock_type", "product", "chemistry", "kit", "basecaller", "raw_signal", "host_or_spike",
            "Run", "Experiment", "BioProject", "BioSample", "Study_Pubmed_id", "Model", "ReleaseDate",
            "spots", "bases", "avgLength", "LibraryStrategy", "LibrarySelection", "LibrarySource",
            "ScientificName", "SampleName", "LibraryName", "exp_title", "study_title", "library_protocol",
            "sample_attributes", "submitted_format", "submitted_ftp", "download_path"]
    d = d.sort_values(["score", "bases"], ascending=False)
    d[keep].to_csv(a.out_runs, sep="\t", index=False)

    g = d.groupby(["BioProject", "mock_type", "product"], dropna=False).agg(
        score=("score", "max"), runs=("Run", "size"), gbases=("bases", lambda x: round(x.sum() / 1e9, 2)),
        median_read_len=("avgLength", "median"), chemistry=("chemistry", lambda x: ",".join(sorted(set(x) - {""}))),
        kit=("kit", lambda x: ",".join(sorted(set(x) - {""}))), raw_signal=("raw_signal", "max"),
        host_or_spike=("host_or_spike", lambda x: ",".join(sorted(set(x) - {""}))),
        instrument=("Model", lambda x: ",".join(sorted(set(x.dropna())))), pubmed=("Study_Pubmed_id", "first"),
        released=("ReleaseDate", "min"), title=("study_title", "first"), example_run=("Run", "first"),
    ).reset_index().sort_values(["score", "gbases"], ascending=False)
    g.to_csv(a.out_candidates, sep="\t", index=False)
    counts = g["mock_type"].value_counts().to_dict()
    print(f"rank: {len(d)} runs, {len(g)} candidate datasets {counts} -> {a.out_candidates}", file=sys.stderr)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("prefilter")
    p.add_argument("--runinfo", required=True)
    p.add_argument("--out", required=True)
    r = sub.add_parser("rank")
    r.add_argument("--runinfo", required=True)
    r.add_argument("--experiments", required=True)
    r.add_argument("--attributes", required=True)
    r.add_argument("--ena", help="ENA filereport TSV (submitted files: raw signal check)")
    r.add_argument("--out-runs", required=True)
    r.add_argument("--out-candidates", required=True)
    a = ap.parse_args()
    {"prefilter": prefilter, "rank": rank}[a.cmd](a)


if __name__ == "__main__":
    main()
