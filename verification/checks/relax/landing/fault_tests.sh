#!/bin/sh
# Planted-fault tests for the fibre-landing certificate (run after run_landing.sh, which leaves ckpt_B.json).
# Each planted fault must make the pipeline abort or report INSIDE: False. About 6 minutes.
set -u
HERE=$(cd "$(dirname "$0")" && pwd); STUDY=${STUDY_DIR:?set STUDY_DIR}
T=$(mktemp -d); cp "$HERE"/*.py "$HERE"/*.json "$T"/; cp "$HERE"/ckpt_B.json "$T"/ 2>/dev/null
cd "$T"; FAIL=0
# 1. wrong fold: fold B moved off the critical manifold (E + 1e-6)
python3 -I - "${CERT_JSON:-$STUDY/cert_manifold.json}" > cert_bad.json <<'PY'
import json, sys
from flint import arb
C = json.load(open(sys.argv[1]))
for f in C['folds']:
    if not arb(f['u']) > 8: f['E'] = (arb(f['E']) + arb('1e-6')).str(30)
print(json.dumps(C))
PY
if STUDY_DIR="$STUDY" CERT_JSON=cert_bad.json python3 -I localexit.py > f1.log 2>&1; then echo "FAULT 1 (wrong fold, localexit) NOT DETECTED"; FAIL=1; else grep -q GUARD f1.log && echo "fault 1 (wrong fold, localexit): aborted by guard"; fi
if STUDY_DIR="$STUDY" CERT_JSON=cert_bad.json timeout 300 python3 -I tube.py B 1e-3 5 0.01 > f2.log 2>&1; then echo "FAULT 2 (wrong fold, tube) NOT DETECTED"; FAIL=1; else grep -q GUARD f2.log && echo "fault 2 (wrong fold, tube): aborted by guard"; fi
# 0. positive control: the unperturbed time phase must succeed in this copy
STUDY_DIR="$STUDY" timeout 400 python3 -I tube_t.py B 0.02 > f0.log 2>&1
if grep -q "INSIDE: True" f0.log; then echo "control (no fault): inside"; else echo "CONTROL FAILED"; FAIL=1; fi
# 3. end check against a basin 10x too small
STUDY_DIR="$STUDY" FAULT_ENDBASIN=0.1 timeout 400 python3 -I tube_t.py B 0.02 > f3.log 2>&1
if grep -q "INSIDE: True" f3.log; then echo "FAULT 3 (basin x0.1) NOT DETECTED"; FAIL=1; else echo "fault 3 (basin x0.1): not inside"; fi
# 4. rate constant k1 perturbed by 1e-5 in the rigorous vector field of the time phase
STUDY_DIR="$STUDY" FAULT_K0=1.00001 timeout 400 python3 -I tube_t.py B 0.02 > f4.log 2>&1
if grep -q "INSIDE: True" f4.log; then echo "FAULT 4 (k1 x 1.00001) NOT DETECTED"; FAIL=1; else echo "fault 4 (k1 x 1.00001): not inside or aborted"; fi
# 5. start fraction beyond the local-exit certificate (SIGF = 1.5)
if STUDY_DIR="$STUDY" timeout 300 python3 -I tube.py B 1e-3 5 1.5 > f5.log 2>&1; then echo "FAULT 5 (SIGF 1.5) NOT DETECTED"; FAIL=1; else grep -q "GUARD: SIGF" f5.log && echo "fault 5 (SIGF 1.5): aborted by guard" || { echo "FAULT 5 aborted without the guard"; FAIL=1; }; fi
# 6-8. tampered checkpoints at the s-to-t handover
cp ckpt_B.json ckpt_B.json.orig
python3 -I -c "
import json; d=json.load(open('ckpt_B.json')); d['r']*=1e-3; json.dump(d,open('ckpt_B.json','w'))"
STUDY_DIR="$STUDY" timeout 400 python3 -I tube_t.py B 0.02 > f6.log 2>&1
if grep -q "GUARD: checkpoint payload" f6.log; then echo "fault 6 (checkpoint radius x1e-3): refused"; else echo "FAULT 6 NOT DETECTED"; FAIL=1; fi
cp ckpt_B.json.orig ckpt_B.json
python3 -I -c "
import json; d=json.load(open('ckpt_B.json')); k=d['k']; d['Zn'][k]=[z+1e-4 for z in d['Zn'][k]]; json.dump(d,open('ckpt_B.json','w'))"
STUDY_DIR="$STUDY" timeout 400 python3 -I tube_t.py B 0.02 > f7.log 2>&1
if grep -q "GUARD: checkpoint payload" f7.log; then echo "fault 7 (checkpoint centre shifted 1e-4): refused"; else echo "FAULT 7 NOT DETECTED"; FAIL=1; fi
cp ckpt_B.json.orig ckpt_B.json
python3 -I -c "
import sys; sys.path.insert(0, '.'); import ckauth; d=ckauth.load('ckpt_B.json'); a=d['auth']; d=ckauth.seal(d, a, False); ckauth.dump(d, 'ckpt_B.json')"
STUDY_DIR="$STUDY" timeout 400 python3 -I tube_t.py B 0.02 > f8.log 2>&1
if grep -q "GUARD: checkpoint was not written at a SWITCH" f8.log; then echo "fault 8 (resealed checkpoint without switch flag): refused"; else echo "FAULT 8 NOT DETECTED"; FAIL=1; fi
cp ckpt_B.json.orig ckpt_B.json
python3 -I -c "
import json; d=json.load(open('basins.json')); d[list(d)[0]]['rmax']*=1.0000001; json.dump(d, open('basins.json','w'))"
STUDY_DIR="$STUDY" timeout 400 python3 -I tube_t.py B 0.02 > f9.log 2>&1
if grep -q "GUARD: checkpoint was written from different inputs" f9.log; then echo "fault 9 (basins.json changed after the s-phase): refused"; else echo "FAULT 9 NOT DETECTED"; FAIL=1; fi
cd /; rm -rf "$T"
[ $FAIL = 0 ] && echo "fault tests OK" || { echo "fault tests FAILED"; exit 1; }
