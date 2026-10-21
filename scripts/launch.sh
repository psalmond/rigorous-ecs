#!/usr/bin/env bash
# Launch a long run detached; print the PID of the python process itself (not a wrapper shell).
# Usage: scripts/launch.sh LOGFILE python3 script.py args...
set -euo pipefail
cd "$(dirname "$0")/.."
log=$1; shift
nohup "$@" > "$log" 2>&1 < /dev/null &
pid=$!
sleep 1
echo "$(date -u +%FT%TZ) PID $pid : $*" >> logs/PIDS.log
echo "$pid"
