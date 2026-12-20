#!/usr/bin/env bash
# Classification + BLAST on the Week 2 read sets, with the refset_v3 databases added (2026-12-20). Run detached:
#   setsid nohup bin/rerun_classify_blast_v3.sh > ~/dna_data/FYP/outputs/_runs/rerun_classify_blast_v3_<date>.log 2>&1 < /dev/null &
#
# Same 60 QC read sets as bin/week2_run.sh (Guppy 6.2.1 HAC, Dorado 0.9.6 HAC + SUP x trim none/porechop x
# mean-error Q 0/7/8/9/10 x min length 0/500). Basecall, trim and QC are not rerun: -resume takes them from the cache.
#   classify: Kraken2 (confidence 0) on standard_8gb, refset_v2 + new refset_v3, refset_v3_nohost
#   blast:    megablast on refset_v2, core_nt + new refset_v3, refset_v3_nohost, core_nt_host
# BLAST tasks from Week 2 also rerun: host_taxid changed (Ulva 3118 -> Solieriaceae 31441), which changes their host
# counts. Unchanged Kraken2 tasks stay cached (same inputs, same results).
# A failed task does not stop the others (errorStrategy=ignore); failures are listed in the run's trace.tsv.
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
log() { echo "[$(date '+%F %T')] [rerun_v3] $*"; }

log "start; repo $REPO ($(git -C "$REPO" rev-parse --short HEAD))"
export FYP_NXF_ARGS="-process.errorStrategy=ignore"
"$REPO/run_pipeline.sh" "$REPO/config/experiment.yaml" --mode full \
  --select basecall=guppy-6.2.1:hac,dorado-0.9.6:hac,dorado-0.9.6:sup \
  --select trim=none,porechop --select qfilter=meanerr \
  --select minq=0,7,8,9,10 --select minlen=0,500 \
  --select analysis=classify,blast --select classifier=kraken2 --select confidence=0 \
  --select classify.refdb=standard_8gb,refset_v2,refset_v3,refset_v3_nohost \
  --select blast.refdb=refset_v2,core_nt,refset_v3,refset_v3_nohost,core_nt_host --select blast_tool=megablast
touch "$HOME/dna_data/FYP/outputs/_runs/RERUN_V3_DONE"
log "done"
