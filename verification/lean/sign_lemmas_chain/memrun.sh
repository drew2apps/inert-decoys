#!/bin/bash
# usage: memrun.sh logfile cmd... ; prints peak RSS (kB) of the process tree, exit code
log=$1; shift
"$@" > "$log" 2>&1 &
pid=$!; peak=0
while kill -0 $pid 2>/dev/null; do r=$(ps -o rss= -p $pid 2>/dev/null | tr -d ' '); [ -n "$r" ] && [ "$r" -gt "$peak" ] && peak=$r; sleep 1; done
wait $pid; ec=$?
echo "peak_kB=$peak exit=$ec" >> "$log"; echo "peak_kB=$peak exit=$ec"
