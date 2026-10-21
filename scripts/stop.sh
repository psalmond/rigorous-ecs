#!/usr/bin/env bash
# Stop a run and any children, by PID (never by pattern).  Usage: scripts/stop.sh PID
set -u
pid=$1
pkill -TERM -P "$pid" 2>/dev/null || true
kill -TERM "$pid" 2>/dev/null || true
sleep 2
if ps -p "$pid" >/dev/null 2>&1; then echo "$pid still alive"; else echo "$pid stopped"; fi
echo "$(date -u +%FT%TZ) STOP $pid" >> "$(dirname "$0")/../logs/PIDS.log"
