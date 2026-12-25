#!/bin/bash
# check `sign-lemmas-and-witnesses` CI (< 3 min, one core). Reads study `sign-lemmas-and-witnesses` files read-only. --lean additionally rebuilds study `sign-lemmas-and-witnesses`'s Lean library,
# the check `sign-lemmas-and-witnesses` NINE_R chain (base file ~7 min) and the check `sign-lemmas-and-witnesses` tie/forgery file (about 15 min in total, peak 3.7 GB).
set -e; cd "$(dirname "$0")"
python3 -I t_h2_exact.py | tee /dev/stderr | grep -q "a6NINER literal equal: True 400 neg 112"
python3 -I t_h1_ids.py | tee /dev/stderr | grep -q "ALL OK"
python3 -I t_h3_wit.py $(cd ../../results/sign-lemmas-and-witnesses/witness && ls Wit_*.lean | sed 's/.lean//') | tee /dev/stderr | grep -c "reactions match ours: True | steady: True | zero mult 4 | (l^2+w^2) divides: True | G proportional to cert G: True True | rest Routh-stable: True | Re dlam/dalpha sign: -" | grep -qx 14
python3 -I t_h4_bt.py | tee /dev/stderr | grep -q "equal: True  sign(ab) = -1"
python3 -I t_h4_hopfrest.py | tee /dev/stderr | grep -c "divides: True, rest Routh-stable: True, l1 sign: -1" | grep -qx 4
python3 -I t_h4_survey.py | tee /dev/stderr | grep -q "a/b agrees with lane at 21 of 21"
python3 -I t_h4_flip.py 7 | tee /dev/stderr | grep -c "sign(ab)=+1, sign(l1)=+1 | kon=.*sign(ab)=-1, sign(l1)=-1" | grep -qx 5
python3 -I t_h5_nofire.py | tee /dev/stderr | grep -q "W - X in a law"
python3 -I t_h5.py | tee /dev/stderr | grep -q "Markevich published + decoy on M_MKP3: .*'ok': True"
if [ "$1" = "--lean" ]; then
  lean/build_seq.sh
  python3 -I gen_ninerchain.py 2 lean_chain && lean_chain/build_chain.sh
  L=lean
  (cd lean_chain && LEAN_PATH=../lean/build:build $L -o build/CheckTie.olean CheckTie.lean && LEAN_PATH=../lean/build:build $L CheckAudit.lean | grep -E "NONSTANDARD|audited")
  (cd wit && for m in WitLib Wit_NINE_MpE Wit_NINER_M; do LEAN_PATH=build $L -o build/$m.olean $m.lean; done && LEAN_PATH=build $L CheckWForge.lean && LEAN_PATH=build $L WForge.lean)
fi
echo "CI OK"
