#!/usr/bin/env bash
# Watchdog for the detached refset_v2 + refset_v2_nohost build (bin/download_databases.sh).
# Every CHECK seconds it logs RAM and the busiest process, and:
#   - every level has refdb/<level>/refset.tsv and the build has ended -> logs the result, exits 0
#   - the build has ended but a level is missing                       -> starts the build again
#   - no process of the build used any CPU for STALL seconds (hung)    -> stops that build, starts it again
# A finished level is skipped on a restart; an unfinished level is rebuilt from its start.
# Folder growth is NOT used (unlike watch_download.sh): builders can run for hours without writing.
# Only processes in the build's own session (SID) are ever stopped.
#
# Usage: setsid nohup bin/watch_build.sh SID BUILD_LOG WATCHDOG_LOG > /dev/null 2>&1 < /dev/null &
# Settings (environment): CHECK=300 STALL=7200 MAX_RESTARTS=3 THREADS=32 LEVELS="refset_v2 refset_v2_nohost"
set -uo pipefail
[[ $# -eq 3 && "$1" =~ ^[0-9]+$ ]] || { sed -n '2,13p' "$0"; exit 2; }
sid="$1" blog="$2" wlog="$3"
cd "$(dirname "${BASH_SOURCE[0]}")/.." || exit 1
DB="${FYP_DB:-$HOME/dna_data/FYP/databases}"
check="${CHECK:-300}" stall="${STALL:-7200}" max="${MAX_RESTARTS:-3}"
read -ra levels <<< "${LEVELS:-refset_v2 refset_v2_nohost}"
runner="${RUNNER:-bin/download_databases.sh}"    # replaced only in tests
log() { printf '[%(%F %H:%M:%S)T] [watchdog] %s\n' -1 "$*" >> "$wlog"; }
exec 8> "$DB/.watch.build_refset_v2"
flock -n 8 || { echo "a build watchdog is already running"; exit 3; }

procs() { ps -s "$sid" -o stat=,pid=,cputimes=,rss=,comm= 2> /dev/null | awk '$1 !~ /^Z/'; }
alive() { [[ -n "$(procs)" ]]; }
missing() { local l; for l in "${levels[@]}"; do [[ -s "$DB/refdb/$l/refset.tsv" ]] || printf '%s ' "$l"; done; }
start() {
  n=$((n + 1)); log "starting the build again ($n/$max)"
  THREADS="${THREADS:-32}" RESTARTS=2 setsid nohup bash -c \
    'r="$1"; shift; for l in "$@"; do "$r" "$l" || exit 1; done; echo "chain ended"' _ "$runner" "${levels[@]}" \
    >> "$blog" 2>&1 < /dev/null 8>&- &
  sid=$!; sleep 2; log "build session is now $sid"
}

n=0 last="" changed=$SECONDS
log "watching build session $sid; levels: ${levels[*]}; stall limit ${stall} s"
while true; do
  if ! alive; then
    m="$(missing)"
    if [[ -z "$m" ]]; then
      log "BUILD COMPLETE: ${levels[*]}"
      bad="$(/usr/bin/grep -E 'done; failed:|FAILED' "$blog" | /usr/bin/grep -v 'failed: none')"
      [[ -n "$bad" ]] && log "WARNING, some classifiers failed: $bad"
      exit 0
    fi
    log "build is not running; unfinished: $m"
    (( n >= max )) && { log "GAVE UP after $n restarts"; exit 1; }
    start; last=""; changed=$SECONDS
  else
    now="$(procs | awk '{print $2, $3}')"
    if [[ "$now" != "$last" ]]; then last="$now"; changed=$SECONDS
    elif (( SECONDS - changed >= stall )); then
      log "no CPU activity for $(( SECONDS - changed )) s: stopping hung build session $sid"
      procs | awk '{print $2}' | xargs -r kill -TERM 2> /dev/null; sleep 10
      procs | awk '{print $2}' | xargs -r kill -KILL 2> /dev/null; sleep 2
      continue
    fi
    log "running; $(free -g | awk 'NR == 2 {print "RAM used " $3 " GB, available " $7 " GB"}'); busiest: $(procs | sort -k4,4nr | awk 'NR == 1 {printf "%s %.1f GB", $5, $4 / 1e6}')"
  fi
  sleep "$check" 8>&-
done
