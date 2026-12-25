#!/bin/sh
# Resumable launcher for the second implementation: NW workers, each restarted (up to 20 times) if it dies.
cd "$(dirname "$0")"
NW=${1:-4}
[ -f my_DFC_R_ME.json ] || python3 -I mybuild.py DFC_R ME
i=0
while [ $i -lt $NW ]; do
  ( n=0; until WORKER=$i CLAIMDIR=claims python3 -I second_slice.py >> second_w$i.log 2>&1; do n=$((n+1)); echo "worker $i restart $n" >> second_launcher.log; [ $n -ge 20 ] && break; sleep 60; done ) &
  i=$((i+1)); sleep 20
done
wait
echo ALLDONE >> second_launcher.log
