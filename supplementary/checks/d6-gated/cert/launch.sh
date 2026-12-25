#!/bin/bash
# Launch N restartable workers for one chart.  usage: launch.sh NET CH N OUTDIR [RSS_LIMIT_MB_PER_WORKER]
# Re-running the same command after a crash/restart resumes: finished slices (OUTDIR/*.json.gz) are skipped and
# a fresh claim directory is used, so slices claimed by dead workers are picked up again.
set -e
NET=$1; CH=$2; N=$3; OUT=$4; LIM=${5:-1200}
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$OUT/logs"; STAMP=$(date +%s); export CLAIMDIR="${CLAIMDIR:-$OUT/claims_$STAMP}"
for i in $(seq 0 $((N-1))); do
  CLAIM=1 SHARD=$i/$N setsid nohup "$HERE/watchdog.sh" $LIM python3 -I "$HERE/worker.py" $NET $CH "$OUT" > "$OUT/logs/w${i}_$STAMP.log" 2>&1 &
done
echo "started $N workers, claims in $CLAIMDIR, logs in $OUT/logs"
[ -n "$NOWAIT" ] && exit 0
while pgrep -f "worker.py $NET $CH $OUT" > /dev/null; do sleep 30; done
echo "all workers exited"; ls "$OUT"/*.json.gz | wc -l
