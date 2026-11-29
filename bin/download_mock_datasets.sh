#!/usr/bin/env bash
# Download selected mock community runs from NCBI SRA (+ raw signal from ENA when it exists).
# Guide: docs/mock_community_dataset_guide.pdf
#
# Usage: bin/download_mock_datasets.sh (--runs SRR1,ERR2,... | --list runs.txt) [--out DIR] [--raw]
#                                     [--threads 8] [--max-size 300G] [--keep-sra]
#   runs.txt: one run accession per line (e.g. the Run column of candidates/runs.tsv you chose)
#   DIR (default ~/dna_data/FYP/mock_datasets/data) gets, per run:
#     <BioProject>/<Run>/<Run>.fastq.gz    reads (fasterq-dump, checked with vdb-validate)
#     <Run>/runinfo.csv, experiment.xml    the run's SRA metadata, kept next to the data
#     <Run>/raw/                           submitted raw signal (FAST5/POD5 tar) from ENA, with --raw
#     <Run>/DOWNLOAD.txt                   tool versions, date, read count check
#   Finished runs are skipped, so the script can be rerun to resume.
#   Long downloads: run it detached so it survives logout:
#     setsid nohup bin/download_mock_datasets.sh --list runs.txt --raw > ~/dna_data/FYP/mock_datasets/download.log 2>&1 < /dev/null &
set -euo pipefail
BASE="${FYP_CONDA_BASE:-$HOME/anaconda3}"
export PATH="$PATH:$BASE/envs/env-analysis/bin:$BASE/envs/sra/bin:$BASE/envs/env-hostile/bin"
export TMPDIR="${TMPDIR:-$HOME/tmp}"
OUT="$HOME/dna_data/FYP/mock_datasets/data" RUNS="" RAW=0 THREADS=8 MAXSIZE=300G KEEP=0
while [[ $# -gt 0 ]]; do
  case "$1" in
    --runs) RUNS="$(echo "$2" | tr ',' '\n')"; shift ;;
    --list) RUNS="$(grep -v '^#' "$2" | awk 'NF {print $1}')"; shift ;;
    --out) OUT="$2"; shift ;;
    --raw) RAW=1 ;;
    --threads) THREADS="$2"; shift ;;
    --max-size) MAXSIZE="$2"; shift ;;
    --keep-sra) KEEP=1 ;;
    *) sed -n '2,17p' "$0"; exit 1 ;;
  esac; shift
done
[[ -n "$RUNS" ]] || { sed -n '2,17p' "$0"; exit 1; }
for t in prefetch fasterq-dump vdb-validate esearch efetch; do
  command -v "$t" > /dev/null || { echo "missing $t: conda install -n env-analysis -c bioconda sra-tools entrez-direct" >&2; exit 1; }
done
ZIP="gzip"; command -v pigz > /dev/null && ZIP="pigz -p $THREADS"
mkdir -p "$OUT" "$TMPDIR"
log() { printf '[%(%F %H:%M:%S)T] %s\n' -1 "$*"; }
retry() { local i; for i in 1 2 3 4 5; do "$@" && return 0; log "  retry $i: $*"; sleep 30; done; return 1; }

for run in $RUNS; do
  meta="$TMPDIR/$run.runinfo.csv"
  get_meta() { esearch -db sra -query "$run[ACCN]" | efetch -format runinfo | awk -F, 'NR == 1 || $1 == "'"$run"'"' > "$meta" && [[ $(wc -l < "$meta") -ge 2 ]]; }
  retry get_meta || { log "$run: not found in SRA, skipped"; continue; }
  proj="$(python3 -c 'import csv,sys; r=list(csv.DictReader(open(sys.argv[1]))); print(r[0]["BioProject"] or "no_bioproject")' "$meta")"
  spots="$(python3 -c 'import csv,sys; r=list(csv.DictReader(open(sys.argv[1]))); print(r[0]["spots"] or 0)' "$meta")"
  d="$OUT/$proj/$run"
  [[ -s "$d/DOWNLOAD.txt" ]] && { log "$run: done before, skipped"; continue; }
  mkdir -p "$d" && mv "$meta" "$d/runinfo.csv"
  get_xml() { esearch -db sra -query "$run[ACCN]" | efetch -format xml > "$d/experiment.xml"; }
  retry get_xml || log "$run: experiment XML not saved"

  log "$run ($proj): prefetch, $spots spots"
  retry prefetch "$run" --max-size "$MAXSIZE" --output-directory "$d" --progress > /dev/null
  sra="$(find "$d/$run" -name "$run.sra*" | head -1)"
  vdb-validate "$sra" > "$d/vdb-validate.log" 2>&1 || { log "$run: vdb-validate FAILED (see $d/vdb-validate.log)"; continue; }
  log "$run: fasterq-dump"
  fasterq-dump "$sra" --threads "$THREADS" --temp "$TMPDIR" --outdir "$d" > /dev/null
  n=0
  for fq in "$d"/*.fastq; do
    n=$(( n + $(wc -l < "$fq") / 4 )); $ZIP "$fq"
  done
  [[ "$n" -eq "$spots" ]] || log "$run: WARNING read count $n != SRA spots $spots"
  [[ "$KEEP" -eq 1 ]] || rm -rf "$d/$run"

  if [[ "$RAW" -eq 1 ]]; then   # raw signal is only kept where the submitter uploaded it (ENA: OXFORDNANOPORE_NATIVE)
    ena="$(curl -sS --retry 5 --max-time 120 "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$run&result=read_run&fields=submitted_format,submitted_ftp,submitted_md5&format=tsv" | tail -n +2 || true)"
    if echo "$ena" | grep -q OXFORDNANOPORE_NATIVE; then
      mkdir -p "$d/raw"
      paste <(echo "$ena" | cut -f2 | tr ';' '\n') <(echo "$ena" | cut -f3 | tr ';' '\n') | while read -r url md5; do
        f="$d/raw/$(basename "$url")"
        log "$run: raw signal $(basename "$url")"
        retry curl -fL -C - --retry 5 -o "$f" "https://$url"
        [[ -z "$md5" || "$(md5sum "$f" | cut -d' ' -f1)" == "$md5" ]] || log "$run: md5 MISMATCH for $f"
      done
    else
      log "$run: no raw signal submitted (basecalled reads only)"
    fi
  fi
  {
    echo "run=$run bioproject=$proj downloaded=$(date -u +%FT%TZ)"
    echo "reads=$n sra_spots=$spots"
    echo "prefetch=$(prefetch -V 2>&1 | grep -o '[0-9.]*$') fasterq-dump=$(fasterq-dump -V 2>&1 | grep -o '[0-9.]*$')"
  } > "$d/DOWNLOAD.txt"
  log "$run: done ($n reads)"
done
log "finished"
