#!/usr/bin/env bash
# Week 2 of the Phase 1 workplan (docs/phase1_workplan_revised.pdf), meant to run detached:
#   setsid nohup bin/week2_run.sh > ~/dna_data/FYP/outputs/_runs/week2_<date>.log 2>&1 < /dev/null &
#
# 1) Core pipeline run: 3 basecalls of all 10 FAST5 files (Guppy 6.2.1 HAC, Dorado 0.9.6 HAC + SUP, min-Q 0)
#    x trim none/porechop x mean-error Q 0/7/8/9/10 x min length 0/500, failed reads kept;
#    Kraken2 + Bracken (standard_8gb, refset_v2) and megablast (refset_v2, core_nt) on passed and failed reads.
#    run_pipeline.sh ends with collect_results.py and collect_compositions.py (_summary/).
# 2) Host identification: all Dorado SUP reads (trim none, Q0) against the green-algal organelle panel.
# A failed task does not stop the others (errorStrategy=ignore); failures are listed in the run's trace.tsv.
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
OUT=/home/induwara/dna_data/FYP/outputs
PANEL=/home/induwara/dna_data/FYP/databases/panels/green_organelles
ENVS="${FYP_CONDA_BASE:-$HOME/anaconda3}/envs"
log() { echo "[$(date '+%F %T')] [week2] $*"; }

log "start; repo $REPO"
export FYP_NXF_ARGS="-process.errorStrategy=ignore"
"$REPO/run_pipeline.sh" "$REPO/config/experiment.yaml" --mode full \
  --select basecall=guppy-6.2.1:hac,dorado-0.9.6:hac,dorado-0.9.6:sup \
  --select trim=none,porechop --select qfilter=meanerr \
  --select minq=0,7,8,9,10 --select minlen=0,500 \
  --select analysis=classify,blast --select classifier=kraken2 --select confidence=0 \
  --select classify.refdb=standard_8gb,refset_v2 \
  --select blast.refdb=refset_v2,core_nt --select blast_tool=megablast
log "pipeline finished"

QC="$OUT/basecaller=dorado-0.9.6/model=sup/trim=none/qfilter=meanerr/minq=0/minlen=0"
HID="$OUT/_host_id"
mkdir -p "$HID"
if [[ -s "$QC/passed.fastq.gz" ]]; then
  N=$(cat "$QC/passed.fastq.gz" "$QC/failed.fastq.gz" | zcat | awk 'END{print NR/4}')
  log "host id: $N reads from $QC"
  "$ENVS/env-align/bin/minimap2" -t 32 -cx map-ont --secondary=no "$PANEL/green_organelles.fa" \
      "$QC/passed.fastq.gz" "$QC/failed.fastq.gz" > "$HID/reads_vs_green_organelles.paf" 2> "$HID/minimap2.log"
  (cd "$HID" && "$ENVS/env-analysis/bin/python" "$REPO/bin/host_id.py" \
      --paf reads_vs_green_organelles.paf --panel "$PANEL/green_organelles.tsv" --n-reads "$N" --prefix host_id)
  {
    echo "reads: $QC/{passed,failed}.fastq.gz ($N reads)"
    echo "panel: $PANEL (md5 $(md5sum < "$PANEL/green_organelles.fa" | cut -d' ' -f1))"
    echo "minimap2: $("$ENVS/env-align/bin/minimap2" --version) -cx map-ont --secondary=no"
    echo "filter: primary, block >= 200 bp, identity >= 0.80, best hit per read"
    echo "date: $(date -u +%FT%TZ)"
  } > "$HID/SOURCE.txt"
else
  log "host id skipped: $QC/passed.fastq.gz missing (Dorado SUP basecall failed?)"
fi
touch "$OUT/_runs/WEEK2_DONE"
log "done"
