#!/bin/sh
# check `decoy-criterion` CI (< 3 min on 1 core). Usage: sh ci.sh (from ../../checks/decoy-criterion)
set -e
cd "$(dirname "$0")"
LEAN=${LEAN:-lean}
python3 -I t_q1.py                       # Q1 generic symbolic (n=2..4) + 108 exact checks from reactions
python3 -I t_poly.py ${FULL:+full}       # a5,a6 sign patterns, Lemma A5 identity, ME/MppF identity (FULL=1 adds NINE_R, +90 s)
python3 -I t_lib.py                      # own Berkowitz vs flint, own Routh vs numpy
python3 -I t_cex_verify.py               # converse counterexamples (stable core + binder -> exact +-i w)
python3 -I t_crosscheck.py                     # lane's 14 witnesses + Lean N/Yt literals + double-zero example
timeout 120 python3 -I t_dich.py NINE 300 3 9   # exact dichotomy smoke run (writes dich_NINE_3_9.json)
if command -v "$LEAN" >/dev/null 2>&1; then (cd lean && "$LEAN" CheckConverse.lean)
elif [ "${REQUIRE_LEAN:-0}" = 1 ]; then echo "lean not found (REQUIRE_LEAN=1)"; exit 1
else echo "skipped: lean not found"; fi
echo CI-OK
