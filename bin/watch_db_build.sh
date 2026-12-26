#!/usr/bin/env bash
# Watchdog for the refset_v3 / refset_v3_nohost / standard_host database builds (bin/download_databases.sh).
# Every CHECK seconds, for each target that is not finished:
#   - not running and its prerequisite is finished -> start it (detached; it resumes what is done)
#   - running, but neither the CPU time of its process tree nor the bytes in its folders changed
#     for STALL seconds (hung download or build)  -> stop that tree, start it again
# Downloads resume on restart: k2 --resume skips md5-verified genomes, FTP taxonomy files continue from
# the last byte, and every finished step has a marker (.done_*, refset.tsv, hash.k2d, kmer_distrib).
# Writes $DB/V3_HOST_BUILD_DONE when all targets are finished. Only processes it can trace to a
# download_databases.sh <target> process are ever stopped.
#
# Usage: setsid nohup bin/watch_db_build.sh > /dev/null 2>&1 < /dev/null &
# Settings (environment): CHECK=300 STALL=2700 MAX_RESTARTS=30 THREADS=48
set -uo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DB="${FYP_DB:-$HOME/dna_data/FYP/databases}"; R="$DB/refdb"
RUNNER="$REPO/bin/download_databases.sh"
CHECK="${CHECK:-300}" STALL="${STALL:-2700}" MAX="${MAX_RESTARTS:-30}"
export THREADS="${THREADS:-48}"
WLOG="$DB/watch_v3_host_2026-12-19.log"
TARGETS=(refset_v3 refset_v3_nohost standard_host)
declare -A AFTER=([refset_v3]="" [refset_v3_nohost]="refset_v3" [standard_host]="refset_v3")
declare -A LOGF=([refset_v3]="$DB/build_refset_v3_2026-12-19.log" [refset_v3_nohost]="$DB/build_refset_v3_nohost_2026-12-19.log"
                 [standard_host]="$DB/build_standard_host_2026-12-19.log")
declare -A DIRS=([refset_v3]="$R/refset_v3" [refset_v3_nohost]="$R/refset_v3_nohost"
                 [standard_host]="$R/_k2_refseq $R/standard_8gb_host $R/standard_16gb_host $R/pluspfp_16gb_host")
declare -A SIG=() CHANGED=() RESTARTS=()
log() { printf '[%(%F %H:%M:%S)T] [watchdog] %s\n' -1 "$*" >> "$WLOG"; }
exec 8> "$DB/.watch.v3_host"
flock -n 8 || { echo "watch_db_build.sh is already running"; exit 3; }

done_target() {
  case "$1" in
    refset_v3|refset_v3_nohost) [[ -s "$R/$1/refset.tsv" ]] ;;
    standard_host) local n; for n in standard_8gb_host standard_16gb_host pluspfp_16gb_host; do
        [[ -s "$R/$n/kraken2/hash.k2d" && -e "$R/$n/kraken2/.done_build" && -s "$R/$n/kraken2/database150mers.kmer_distrib" ]] || return 1
      done ;;
  esac
}
# PID of the outer "download_databases.sh <target>" process (exact argv match, never a text search)
outer_pid() {
  local p a
  for p in /proc/[0-9]*; do
    mapfile -d '' a < "$p/cmdline" 2> /dev/null || continue
    [[ "${#a[@]}" -ge 3 && "${a[0]##*/}" == bash && "${a[1]}" == "$RUNNER" && "${a[2]}" == "$1" ]] || continue
    [[ -z "$(tr '\0' '\n' < "$p/environ" 2> /dev/null | grep -x 'FYP_INNER=1')" ]] && { echo "${p#/proc/}"; return; }
  done
}
tree() {   # the PID and all its descendants
  local all; all="$(ps -e -o pid=,ppid=)"
  awk -v r="$1" '{kid[$2] = kid[$2] " " $1} END {q[1] = r; n = 1; for (i = 1; i <= n; i++) { print q[i]; m = split(kid[q[i]], k, " "); for (j = 1; j <= m; j++) q[++n] = k[j] } }' <<< "$all"
}
signature() {   # CPU ticks of the tree + bytes in the target's folders
  local cpu=0 p f bytes
  for p in $(tree "$1"); do
    f=($(sed 's/^.*) //' "/proc/$p/stat" 2> /dev/null)); [[ ${#f[@]} -gt 14 ]] && cpu=$((cpu + f[11] + f[12] + f[13] + f[14]))
  done
  bytes=$(du -sb ${DIRS[$2]} 2> /dev/null | awk '{s += $1} END {print s + 0}')
  echo "$cpu $bytes"
}
start() {
  RESTARTS[$1]=$(( ${RESTARTS[$1]:-0} + 1 ))
  log "starting $1 (start ${RESTARTS[$1]}/$MAX)"
  setsid nohup "$RUNNER" "$1" >> "${LOGF[$1]}" 2>&1 < /dev/null 8>&- &
  SIG[$1]=""; CHANGED[$1]=$SECONDS
}
stop_tree() {
  local pids; pids="$(tree "$1" | tr '\n' ' ')"
  log "stopping $2 (PIDs $pids)"
  kill -TERM $pids 2> /dev/null; sleep 15; kill -KILL $pids 2> /dev/null; sleep 2
}

log "watching ${TARGETS[*]}; check every ${CHECK}s, stall limit ${STALL}s, max ${MAX} starts per target"
while true; do
  all_done=1
  for t in "${TARGETS[@]}"; do
    if done_target "$t" && [[ -z "$(outer_pid "$t")" ]]; then continue; fi
    all_done=0
    pid="$(outer_pid "$t")"
    if [[ -z "$pid" ]]; then
      pre="${AFTER[$t]}"
      if [[ -n "$pre" ]] && ! done_target "$pre"; then continue; fi
      if (( ${RESTARTS[$t]:-0} >= MAX )); then log "$t: GAVE UP after $MAX starts"; continue; fi
      start "$t"; continue
    fi
    s="$(signature "$pid" "$t")"
    if [[ "$s" != "${SIG[$t]:-}" ]]; then SIG[$t]="$s"; CHANGED[$t]=$SECONDS
    elif (( SECONDS - ${CHANGED[$t]:-$SECONDS} >= STALL )); then
      log "$t: no CPU or disk activity for $(( SECONDS - CHANGED[$t] ))s: hung"
      stop_tree "$pid" "$t"; continue
    fi
    log "$t: running (PID $pid; last activity $(( SECONDS - ${CHANGED[$t]:-$SECONDS} ))s ago; $(tail -1 "${LOGF[$t]}" 2> /dev/null | cut -c1-110))"
  done
  if (( all_done )); then
    touch "$DB/V3_HOST_BUILD_DONE"; log "ALL DONE: ${TARGETS[*]}"; exit 0
  fi
  sleep "$CHECK" 8>&-
done
