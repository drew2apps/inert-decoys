#!/bin/bash
# usage: watchdog.sh LIMIT_MB cmd...   (kills the command if its RSS (incl. children) exceeds LIMIT_MB)
LIM=$1; shift
"$@" & P=$!
while kill -0 $P 2>/dev/null; do
  R=$(ps -o rss= --ppid $P -p $P 2>/dev/null | awk '{s+=$1} END {print int(s/1024)}')
  if [ "${R:-0}" -gt "$LIM" ]; then echo "WATCHDOG: RSS ${R} MB > ${LIM} MB, killing $P" >&2; kill -9 $P; fi
  sleep 2
done
wait $P
