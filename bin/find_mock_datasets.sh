#!/usr/bin/env bash
# Find Oxford Nanopore mock community datasets in NCBI SRA and collect their metadata.
# Guide: docs/mock_community_dataset_guide.pdf
#
# Usage: bin/find_mock_datasets.sh [--out DIR] [--query 'extra Entrez terms'] [--all-platforms]
#   DIR (default ~/dna_data/FYP/mock_datasets/search_<date>) gets:
#     query.txt              the exact Entrez query
#     runinfo.csv            SRA RunInfo for every hit (run, size, platform, BioProject, BioSample, ...)
#     experiments.txt        experiments kept by the prefilter (mock-like names / synthetic metagenome)
#     experiment.tsv         title, study, design, library protocol, instrument per experiment (SRA XML)
#     sample_attributes.tsv  every BioSample attribute (tag=value) per experiment
#     ena_files.tsv          submitted files per run from ENA (raw signal FAST5/POD5 available?)
#     runs.tsv               one row per run, classified and scored
#     candidates.tsv         one row per BioProject x mock product, best first  <- start here
# Needs EDirect (esearch, efetch, xtract) and python with pandas: both in env-analysis.
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BASE="${FYP_CONDA_BASE:-$HOME/anaconda3}"
export PATH="$BASE/envs/env-analysis/bin:$PATH"
export TMPDIR="${TMPDIR:-$HOME/tmp}"
OUT="$HOME/dna_data/FYP/mock_datasets/search_$(date +%F)"
EXTRA="" PLATFORM='AND "oxford nanopore"[Platform]'
while [[ $# -gt 0 ]]; do
  case "$1" in
    --out) OUT="$2"; shift ;;
    --query) EXTRA="AND ($2)"; shift ;;
    --all-platforms) PLATFORM="" ;;
    *) sed -n '2,16p' "$0"; exit 1 ;;
  esac; shift
done
mkdir -p "$OUT" "$TMPDIR"
log() { printf '[%(%F %H:%M:%S)T] %s\n' -1 "$*"; }
for t in esearch efetch xtract python; do command -v "$t" > /dev/null || { echo "missing $t (conda env env-analysis)" >&2; exit 1; }; done

# Product names and generic words. "All Fields" also searches sample and library names.
TERMS='"mock community"[All Fields] OR "mock communities"[All Fields] OR "microbial community standard"[All Fields]
 OR "community DNA standard"[All Fields] OR ZymoBIOMICS[All Fields] OR zymo[All Fields]
 OR D6300[All Fields] OR D6305[All Fields] OR D6306[All Fields] OR D6310[All Fields] OR D6311[All Fields]
 OR D6322[All Fields] OR D6323[All Fields] OR D6331[All Fields]
 OR "MSA-1000"[All Fields] OR "MSA-1001"[All Fields] OR "MSA-1002"[All Fields] OR "MSA-1003"[All Fields]
 OR "MSA-2002"[All Fields] OR "MSA-2003"[All Fields] OR "MSA-2006"[All Fields]
 OR "HM-276D"[All Fields] OR "HM-277D"[All Fields] OR "synthetic metagenome"[Organism]'
QUERY="($(echo "$TERMS" | tr '\n' ' ')) $PLATFORM AND \"wgs\"[Strategy] $EXTRA"
echo "$QUERY" > "$OUT/query.txt"

# EDirect retries dropped connections itself; the loop retries a step that still fails.
retry() { local i; for i in 1 2 3 4 5; do "$@" && return 0; log "  retry $i: $*"; sleep 30; done; return 1; }

log "1/5 SRA search + RunInfo"
fetch_runinfo() { esearch -db sra -query "$QUERY" | efetch -format runinfo > "$OUT/runinfo.csv.part" && mv "$OUT/runinfo.csv.part" "$OUT/runinfo.csv"; }
[[ -s "$OUT/runinfo.csv" ]] || retry fetch_runinfo
log "    $(grep -vc '^Run,' "$OUT/runinfo.csv") runs"

log "2/5 prefilter"
python "$REPO/bin/mock_datasets.py" prefilter --runinfo "$OUT/runinfo.csv" --out "$OUT/experiments.txt"

log "3/5 experiment + sample metadata (SRA XML, 100 experiments per request)"
: > "$OUT/experiment.tsv"; : > "$OUT/sample_attributes.tsv"
split -l 100 "$OUT/experiments.txt" "$TMPDIR/mockexp_"
for chunk in "$TMPDIR"/mockexp_*; do
  q="$(sed 's/$/[ACCN]/' "$chunk" | paste -sd' ' | sed 's/ / OR /g')"
  fetch_xml() { esearch -db sra -query "$q" | efetch -format xml > "$chunk.xml"; }
  retry fetch_xml
  xtract -input "$chunk.xml" -pattern EXPERIMENT_PACKAGE -def "-" -element EXPERIMENT@accession \
    -first EXPERIMENT/TITLE STUDY/DESCRIPTOR/STUDY_TITLE STUDY/DESCRIPTOR/STUDY_ABSTRACT DESIGN_DESCRIPTION \
    LIBRARY_CONSTRUCTION_PROTOCOL INSTRUMENT_MODEL SAMPLE@accession SAMPLE/TITLE >> "$OUT/experiment.tsv"
  xtract -input "$chunk.xml" -pattern EXPERIMENT_PACKAGE -element EXPERIMENT@accession \
    -block SAMPLE_ATTRIBUTE -sep "=" -element TAG,VALUE >> "$OUT/sample_attributes.tsv"
  rm -f "$chunk" "$chunk.xml"
done
log "    $(wc -l < "$OUT/experiment.tsv") experiments"

log "4/5 submitted files from ENA (raw signal available?)"
echo -e "run_accession\tsubmitted_format\tsubmitted_ftp" > "$OUT/ena_files.tsv"
python - "$OUT" > "$TMPDIR/mock_projects.txt" <<'EOF'
import sys, pandas as pd
out = sys.argv[1]
d = pd.read_csv(f"{out}/runinfo.csv", dtype=str, on_bad_lines="skip")
exps = set(open(f"{out}/experiments.txt").read().split())
print("\n".join(sorted(d.loc[d.Experiment.isin(exps), "BioProject"].dropna().unique())))
EOF
while read -r p; do
  [[ -z "$p" ]] && continue
  curl -sS --retry 5 --max-time 120 \
    "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$p&result=read_run&fields=run_accession,submitted_format,submitted_ftp&format=tsv" \
    | tail -n +2 >> "$OUT/ena_files.tsv" || log "  ENA lookup failed for $p"
done < "$TMPDIR/mock_projects.txt"

log "5/5 classify and rank"
python "$REPO/bin/mock_datasets.py" rank --runinfo "$OUT/runinfo.csv" --experiments "$OUT/experiment.tsv" \
  --attributes "$OUT/sample_attributes.tsv" --ena "$OUT/ena_files.tsv" \
  --out-runs "$OUT/runs.tsv" --out-candidates "$OUT/candidates.tsv"
log "done: $OUT/candidates.tsv"
