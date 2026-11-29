#!/usr/bin/env python3
"""Write docs/mock_results_table.tex (example results section of the guide) from a candidates.tsv.
Usage: python docs/make_mock_results_table.py ~/dna_data/FYP/mock_datasets/search_<date>/candidates.tsv"""
import os
import sys

import pandas as pd

src = sys.argv[1]
g = pd.read_csv(src, sep="\t").fillna("")
date = os.path.basename(os.path.dirname(os.path.abspath(src))).replace("search_", "")
esc = lambda s: str(s).replace("_", r"\_").replace("&", r"\&").replace("%", r"\%")
counts = g["mock_type"].value_counts().to_dict()


def table(df):
    rows = []
    for _, r in df.iterrows():
        rows.append(" & ".join([f"{r.score:.0f}", esc(r.BioProject), esc(r["product"]), f"{r.gbases:g}",
                                esc(r.chemistry) or "?", esc(r.kit) or "?", "yes" if r.raw_signal == "yes" else "",
                                esc(r.host_or_spike), esc(r.instrument)]) + r" \\")
    head = (r"\begin{center}\scriptsize\begin{tabularx}{\linewidth}{r l Y r l l l l L{2.0cm}}\toprule" "\n"
            r"\textbf{Score} & \textbf{BioProject} & \textbf{Product (from metadata)} & \textbf{Gb} & \textbf{Chem.} & "
            r"\textbf{Kit} & \textbf{Raw} & \textbf{Host} & \textbf{Instrument}\\\midrule" "\n")
    return head + "\n".join(rows) + "\n" + r"\bottomrule\end{tabularx}\end{center}" "\n"


out = [r"\subsection{Example: results of the search on " + date + "}",
       f"The search returned {sum(counts.values())} candidate data sets (BioProject $\\times$ product): "
       f"{counts.get('dna', 0)} known-DNA mocks, {counts.get('cells', 0)} known-cell mocks and "
       f"{counts.get('unknown', 0)} without a recognised product name (custom mocks, or metadata too sparse: check by hand). "
       r"Top known-DNA data sets (first choice):",
       table(g[g.mock_type == "dna"].head(12)),
       r"Top known-cell data sets (fallback):",
       table(g[g.mock_type == "cells"].head(5)),
       r"``?'' = not stated in the SRA metadata: read the paper or library protocol. Scores are a shortlist, not a "
       r"decision: confirm product, lot and chemistry before use (Section~\ref{sec:criteria})."]
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "mock_results_table.tex"), "w").write("\n\n".join(out) + "\n")
print("wrote docs/mock_results_table.tex from", src)
