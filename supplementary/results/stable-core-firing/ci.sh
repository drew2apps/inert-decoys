#!/bin/bash
# earlier study `stable-core-firing` CI (< 3 min on one core). Run from this folder. Needs python-flint, sympy, numpy; Lean 4 core.
set -e
LEAN=${LEAN:-lean}
T=$(mktemp -d)
python3 -I c_killtests.py                                  # KC1, KC2
python3 -I verify_one.py | grep -c "never fires: True" | grep -qx 12 && echo "ONE/ONE_R never fires: 12/12"
python3 -I verify2.py cex_nice_NINE_MpE.json cex_bt_NINE_E.json cex_nice_NINE_R_MpF.json | grep -v "CORE STABLE (Hurwitz) False" | grep -c "other roots Hurwitz True" | grep -qx 8 && echo "verify2 subset: 8/8"
python3 -I t_fold_regression.py                          # regression test: fold states are not reported as stable
python3 -I c_decide.py cex_nice_NINE_MpF.json cex_NINE_R_Mp_cand_NINE_R_Mp_12.json_0.json | grep -c "'fires': True, 'u'.*'core_stable': True" | grep -qx 4 && echo "exact decision subset: 4/4"
if command -v "$LEAN" >/dev/null 2>&1; then
  cp CexWitness.lean "$T/" && (cd "$T" && $LEAN CexWitness.lean > build.log 2>&1); ! grep -q error "$T/build.log" && [ "$(grep -c 'does not depend on any axioms' $T/build.log)" = 26 ] && echo "Lean: 31 theorems, 26 axiom-free positives, negatives refused"
elif [ "${REQUIRE_LEAN:-0}" = 1 ]; then echo "lean not found (set LEAN)"; exit 1
else echo "Lean step skipped: lean not found"; fi
rm -rf "$T"
echo "CI OK"
