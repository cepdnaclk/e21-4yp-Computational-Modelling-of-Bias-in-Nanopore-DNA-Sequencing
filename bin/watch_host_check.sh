#!/usr/bin/env bash
# Watchdog for bin/host_check_rhodophyta.sh: keeps it going until host_check/HOST_CHECK_DONE appears.
# Every CHECK seconds:
#   - DONE file exists                          -> log and exit 0
#   - the job is not running                    -> (crashed, gave up, killed) start it again
#   - it runs but nothing under the download and -> hung (e.g. a stuck NCBI connection): kill its
#     work dirs has changed for STALL seconds       process group and start it again
# Restarts resume: finished genomes (*.fna.gz) and PAFs are skipped; rehydrate resumes per file.
# A half-written minimap2 index is deleted before a restart (the job would otherwise reuse it).
# The job is tracked by PID (PID file), checked against its exact argv, never by `pgrep -f` text.
#
# Usage: bin/watch_host_check.sh [PID of a running host_check_rhodophyta.sh]
# Settings (environment): CHECK=300  STALL=2700 (45 min)  MAX_RESTARTS=30
# Run it detached:
#   setsid nohup bin/watch_host_check.sh PID > /dev/null 2>&1 < /dev/null &
# Messages go to host_check/run.log tagged [watchdog]. One watchdog at a time (lock host_check/.watch.lock).
set -uo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
FYP=/home/induwara/dna_data/FYP
W=$FYP/host_check
G=$FYP/databases/host_candidates
DONE=$W/HOST_CHECK_DONE
LOGF=$W/run.log
PIDF=$W/.job.pid
check="${CHECK:-300}" stall="${STALL:-2700}" max="${MAX_RESTARTS:-30}"
log() { printf '[%(%F %H:%M:%S)T] [watchdog] %s\n' -1 "$*" >> "$LOGF"; }

mkdir -p "$W"
exec 8> "$W/.watch.lock"
flock -n 8 || { echo "a host-check watchdog is already running"; exit 3; }

is_job() {   # PID is alive and its argv is exactly: bash <...>/host_check_rhodophyta.sh
  local pid="$1" a=()
  [[ -n "$pid" && -r /proc/$pid/cmdline ]] || return 1
  mapfile -d '' a < /proc/"$pid"/cmdline
  (( ${#a[@]} == 2 )) && [[ "$(basename "${a[0]}")" == bash && "$(basename "${a[1]}")" == host_check_rhodophyta.sh ]]
}
progress() {   # changes whenever any file under the download or work dirs grows or is touched
  find "$G" "$W" -type f ! -name run.log ! -name '.watch.lock' -printf '%s %T@\n' 2> /dev/null | md5sum | cut -d' ' -f1
}
start() {
  n=$((n + 1))
  if [[ -e "$W/ref/host_candidates.mmi" ]] && ! grep -q 'Real time' "$W/ref/index.log" 2> /dev/null; then
    log "removing unfinished index $W/ref/host_candidates.mmi"; rm -f "$W/ref/host_candidates.mmi"
  fi
  log "starting host_check_rhodophyta.sh (restart $n/$max)"
  cd "$REPO" || exit 1
  setsid bash bin/host_check_rhodophyta.sh >> "$LOGF" 2>&1 < /dev/null &
  echo $! > "$PIDF"
  sleep 30
}

[[ $# -ge 1 ]] && echo "$1" > "$PIDF"
n=0 last="$(progress)" last_change="$SECONDS"
log "watching PID $(cat "$PIDF" 2> /dev/null); done when $DONE exists; stall limit $((stall / 60)) min; check every $((check / 60)) min"
while true; do
  if [[ -e "$DONE" ]]; then log "host check finished ($DONE exists); watchdog exiting"; exit 0; fi
  if (( n >= max )); then log "gave up after $n restarts"; exit 1; fi
  pid="$(cat "$PIDF" 2> /dev/null)"
  if ! is_job "$pid"; then
    log "job (PID ${pid:-none}) is not running and not finished"
    start; last="$(progress)"; last_change="$SECONDS"
  else
    p="$(progress)"
    if [[ "$p" != "$last" ]]; then last="$p"; last_change="$SECONDS"
    elif (( SECONDS - last_change >= stall )); then
      log "no file progress for $(( (SECONDS - last_change) / 60 )) min: killing hung job (process group $pid)"
      kill -TERM -- "-$pid" 2> /dev/null; sleep 30; kill -KILL -- "-$pid" 2> /dev/null
      start; last="$(progress)"; last_change="$SECONDS"
    fi
  fi
  sleep "$check"
done
