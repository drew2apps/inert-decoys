#!/bin/sh
# Resumable, parallel run of the DFC_R (X = ME) pencil certificate in slices (pencil_sliced.py).
# Usage: sh run_dfcr_sliced.sh NWORKERS          (run from this folder; restart it any time, finished slices are kept)
# Each worker logs to wK.log; a slice counts only if its line "slice {...}: terms N negative M ... vals [...]" is in a
# log. Claims of slices that were started but not logged are cleared on start. Memory: about 2-4 GB per worker plus
# CACHE_GB; MEMGATE_GB makes a worker wait before a new slice until that much memory is available.
# When every worker has exited, combine:  python3 -I ./combine_slices.py w*.log shard*.log
set -e
NW=${1:-4}
cd "$(dirname "$0")"
[ -f DFC_R_ME.json ] || python3 -I build.py DFC_R ME
mkdir -p claims_R
python3 -I - <<'PY'
import re, ast, os, glob
done = set()
for f in glob.glob('w*.log') + glob.glob('shard*.log'):
    for line in open(f):
        m = re.match(r'slice (\{.*?\}):', line)
        if m and 'vals' in line:
            d = ast.literal_eval(m.group(1)); done.add('_'.join(str(d[k]) for k in ('t', 'a', 'b')))
for c in os.listdir('claims_R'):
    if c not in done: os.remove(os.path.join('claims_R', c))
print('slices already logged:', len(done))
PY
R=$(ls w*.log shard*.log 2>/dev/null | tr '\n' ',' | sed 's/,$//')
i=0
while [ $i -lt "$NW" ]; do
  GROUP=1 CCACHE_GB=${CCACHE_GB:-0.7} SHARD=$i/$NW STEP1=0 CACHE_GB=${CACHE_GB:-0.7} MEMGATE_GB=${MEMGATE_GB:-5} CLAIMDIR=claims_R RESUME=$R,w$i.log \
    nohup python3 -I pencil_sliced.py DFC_R ME a,b >> w$i.log 2>&1 &
  i=$((i+1)); sleep 30
done
wait
python3 -I ./combine_slices.py w*.log shard*.log | tee combine_R.log
