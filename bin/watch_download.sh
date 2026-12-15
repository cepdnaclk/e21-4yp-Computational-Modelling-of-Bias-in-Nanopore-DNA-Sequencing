#!/usr/bin/env bash
# Watchdog for a bin/download_databases.sh target: keeps it going until a "done" file appears.
# Every CHECK seconds:
#   - DONE file exists                      -> log and exit 0
#   - no copy of the target is running      -> (it gave up, crashed or was killed) start it again
#   - it is running but WATCH_DIR has not   -> it is hung (e.g. a stuck NCBI connection): kill its
#     grown for STALL seconds                  process group and start it again
# Restarts resume: download_databases.sh skips finished files. Gives up after MAX_RESTARTS.
#
# Usage: bin/watch_download.sh TARGET DONE_FILE WATCH_DIR LOG
#   e.g. bin/watch_download.sh fungi ~/dna_data/FYP/databases/refset_genomes_fungi/refset.tsv \
#          ~/dna_data/FYP/databases/refset_genomes_fungi ~/dna_data/FYP/databases/download_fungi_2026-12-15.log
# Settings (environment): CHECK=300  STALL=2700 (45 min)  MAX_RESTARTS=50
# Run it detached:
#   setsid nohup bin/watch_download.sh fungi DONE DIR LOG > /dev/null 2>&1 < /dev/null &
# Its own messages go to LOG, tagged [watchdog]. Only one watchdog per target (lock $DB/.watch.<target>).
set -uo pipefail
[[ $# -eq 4 ]] || { sed -n '2,17p' "$0"; exit 2; }
target="$1" done_f="$2" dir="$3" logf="$4"
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DB="${FYP_DB:-$HOME/dna_data/FYP/databases}"
check="${CHECK:-300}" stall="${STALL:-2700}" max="${MAX_RESTARTS:-50}"
lock="$DB/.lock.$target"
log() { printf '[%(%F %H:%M:%S)T] [watchdog] %s\n' -1 "$*" >> "$logf"; }

exec 8> "$DB/.watch.$target"
flock -n 8 || { echo "a watchdog for $target is already running"; exit 3; }

running() { [[ -e "$lock" ]] && ! flock -n "$lock" true; }    # the download holds this lock while it runs
pgids() {   # process groups of whatever holds the target's lock file (the download's outer loop);
            # found via /proc fds, never by command-line text (that would also match unrelated shells)
  local fd g real; real="$(readlink -f "$lock")"
  for fd in /proc/[0-9]*/fd/*; do
    [[ "$(readlink "$fd" 2> /dev/null)" == "$real" ]] || continue
    g="${fd#/proc/}"; g="${g%%/*}"
    ps -o pgid= -p "$g" 2> /dev/null | tr -d ' '
  done | sort -u | while read -r g; do [[ -n "$g" && "$g" != "$(ps -o pgid= -p $$ | tr -d ' ')" ]] && echo "$g"; done
}
size() { du -sb "$dir" 2> /dev/null | cut -f1; }
start() {
  n=$((n + 1))
  log "starting download_databases.sh $target (restart $n/$max)"
  (cd "$REPO" && setsid nohup bin/download_databases.sh "$target" >> "$logf" 2>&1 < /dev/null &)
  sleep 30
}

n=0 last_size="$(size)" last_change="$SECONDS"
log "watching '$target' (process group(s) $(pgids | tr '\n' ' ')); done when $done_f exists; stall limit ${stall} s"
while true; do
  if [[ -s "$done_f" ]]; then log "$target finished ($done_f exists); watchdog exiting"; exit 0; fi
  if (( n >= max )); then log "gave up after $n restarts"; exit 1; fi

  if ! running; then
    log "$target is not running and not finished"
    start; last_size="$(size)"; last_change="$SECONDS"
  else
    s="$(size)"
    if [[ "$s" != "$last_size" ]]; then last_size="$s"; last_change="$SECONDS"
    elif (( SECONDS - last_change >= stall )); then
      log "$dir has not grown for $(( (SECONDS - last_change) / 60 )) min: killing hung $target"
      for g in $(pgids); do kill -TERM -- "-$g" 2> /dev/null; done
      sleep 30
      for g in $(pgids); do kill -KILL -- "-$g" 2> /dev/null; done
      start; last_size="$(size)"; last_change="$SECONDS"
    fi
  fi
  sleep "$check"
done
