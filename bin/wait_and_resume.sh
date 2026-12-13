#!/usr/bin/env bash
# Watchdog for a job that is already running: wait for it to end, and if its log does not end with
# "finished: ...", wait and start a resuming command (appending to the same log).
#
# Usage: bin/wait_and_resume.sh PID LOG [--wait SECONDS] -- COMMAND [ARGS...]
#   PID      process to wait for (it need not be a child of this shell)
#   LOG      the job's log; success = its last timestamped line contains "finished:"
#   --wait   pause before restarting (default 600 s)
#   COMMAND  run once if the job died; use a command that resumes and retries by itself, e.g.
#            bin/download_databases.sh core_nt (it has its own restart loop)
# Run it detached:
#   setsid nohup bin/wait_and_resume.sh 1234 job.log -- bin/download_databases.sh core_nt > /dev/null 2>&1 < /dev/null &
set -euo pipefail
log() { printf '[%(%F %H:%M:%S)T] [watchdog] %s\n' -1 "$*"; }
[[ $# -ge 4 ]] || { sed -n '2,12p' "$0"; exit 2; }
pid="$1" logf="$2" wait_s=600; shift 2
if [[ "$1" == --wait ]]; then wait_s="$2"; shift 2; fi
[[ "$1" == -- ]] || { sed -n '2,12p' "$0"; exit 2; }
shift

log "watching PID $pid; will run '$*' if it ends without 'finished:'" >> "$logf"
while kill -0 "$pid" 2> /dev/null; do sleep 60; done

if grep '^\[' "$logf" | grep -v '\[watchdog\]' | tail -n 1 | grep -q 'finished:'; then
  log "PID $pid finished normally; nothing to do" >> "$logf"
  exit 0
fi
log "PID $pid ended without 'finished:'; restarting in ${wait_s} s: $*" >> "$logf"
sleep "$wait_s"
exec "$@" >> "$logf" 2>&1 < /dev/null
