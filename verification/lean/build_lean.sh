#!/bin/bash
# Kernel checks of the Lean files (Lean 4 core v4.24.0, no Mathlib; pinned in each lean-toolchain).
# Needs `lean` and `lake` of v4.24.0 on PATH (elan reads lean-toolchain), or LEAN_BIN=<dir with lean, lake>.
# Sequential, one Lean process at a time.  Peak memory: nohopf_dfcr_partial 5.7 GB, sign_lemmas 3.7 GB,
# nohopf_dfc 3.6 GB, stable_witnesses 1.9 GB, sign_lemmas_chain about 2 GB.  Total about 25 minutes on one core.
# Each part prints OK/FAIL; the last line is "LEAN ALL OK" only if every part passed.
set -u
HERE=$(cd "$(dirname "$0")" && pwd); [ -n "${LEAN_BIN:-}" ] && export PATH="$LEAN_BIN:$PATH"
OUT=${LEAN_OUT:-$HERE/../out/lean}; mkdir -p "$OUT"; FAIL=0
EXP="$HERE/../expected/lean"
lean --version | grep -q "4.24.0" || { echo "need Lean 4.24.0 (found: $(lean --version 2>&1))"; exit 2; }
part() { echo "== $1"; }
ok() { echo "OK   $1"; }
bad() { echo "FAIL $1"; FAIL=1; }
audit_same() { sort "$1" > "$OUT/a.tmp"; sort "$2" > "$OUT/b.tmp"; cmp -s "$OUT/a.tmp" "$OUT/b.tmp"; }

part "nohopf_dfc: characteristic polynomial of DFC from the 8 reactions; Delta2..Delta4, B2+, T (851,372 terms) nonnegative; identity (H5)"
( cd "$HERE/nohopf_dfc" && lake build > "$OUT/nohopf_dfc_build.log" 2>&1 ) && ok "build" || bad "build"
( cd "$HERE/nohopf_dfc" && lake env lean Audit.lean 2>&1 | grep -E '^NineCert' > "$OUT/nohopf_dfc_axioms.txt" ) ; audit_same "$OUT/nohopf_dfc_axioms.txt" "$EXP/nohopf_dfc_axioms.txt" && ok "axiom audit as recorded (propext; Classical.choice, Quot.sound only for the ring-algebra lemmas)" || bad "axiom audit"
( cd "$HERE/nohopf_dfc" && lake env lean Forge.lean > "$OUT/nohopf_dfc_forge.log" 2>&1 ) && ok "forged inputs refused (Forge.lean)" || bad "Forge.lean"
( cd "$HERE/nohopf_dfc" && sh forge_flips/run_flips.sh > "$OUT/nohopf_dfc_flips.log" 2>&1 ) && ok "false certificate facts rejected (flips)" || bad "flips"

part "nohopf_dfcr_partial: characteristic polynomial of DFC_R from the 12 reactions; c1..c4, P5, P6, N5, N6, N6P5-N5P6, Delta2, Delta3 (Delta4, B2+, T are not in Lean)"
( cd "$HERE/nohopf_dfcr_partial" && sh build_seq.sh > "$OUT/nohopf_dfcr_partial_build.log" 2>&1 ) && ok "build" || bad "build"
( cd "$HERE/nohopf_dfcr_partial" && lake env lean Audit.lean 2>&1 | grep -E '^NineRCert|^theorems' > "$OUT/nohopf_dfcr_partial_axioms.txt" ) ; audit_same "$OUT/nohopf_dfcr_partial_axioms.txt" "$EXP/nohopf_dfcr_partial_axioms.txt" && ok "axiom audit as recorded" || bad "axiom audit"
( cd "$HERE/nohopf_dfcr_partial" && lake env lean Forge.lean > "$OUT/nohopf_dfcr_partial_forge.log" 2>&1 ) && ok "forged inputs refused" || bad "Forge.lean"

part "sign_lemmas: Lemma A5 (474 terms) and Prop. never (29 terms) for DFC, a6 sign lemmas, DFC_R sign lemmas on the 400-term a6"
( cd "$HERE/sign_lemmas" && LEAN=lean bash build_seq.sh > "$OUT/sign_lemmas_build.log" 2>&1 ) && ok "build, forgeries refused, flip rejected" || bad "build"
( cd "$HERE/sign_lemmas" && LEAN_PATH=build lean Audit.lean 2>&1 > "$OUT/sign_lemmas_audit.txt" ) ; audit_same "$OUT/sign_lemmas_audit.txt" "$EXP/sign_lemmas_audit.txt" && ok "axiom audit as recorded (29 theorems)" || bad "axiom audit"

part "sign_lemmas_chain: coeffF NINE_R 6 = a6NINER (the 400-term a6 of DFC_R computed in the kernel from the reactions)"
( cd "$HERE/sign_lemmas_chain" && python3 -I gen_ninerchain.py 2 "$OUT/chain_gen" > /dev/null && for f in "$OUT"/chain_gen/*.lean; do cmp -s "$f" "$(basename "$f")" || exit 1; done ) && ok "generator reproduces the chain files byte for byte" || bad "generator"
( cd "$HERE/sign_lemmas_chain" && LEAN=lean bash build_chain.sh > "$OUT/sign_lemmas_chain_build.log" 2>&1 && LEAN_PATH=../sign_lemmas/build:build lean -o build/CheckTie.olean CheckTie.lean >> "$OUT/sign_lemmas_chain_build.log" 2>&1 ) && ok "build" || bad "build"
( cd "$HERE/sign_lemmas_chain" && LEAN_PATH=../sign_lemmas/build:build lean CheckAudit.lean 2>&1 | grep -E '^HSign|audited' > "$OUT/sign_lemmas_chain_audit.txt" ) ; audit_same "$OUT/sign_lemmas_chain_audit.txt" "$EXP/sign_lemmas_chain_audit.txt" && ok "axiom audit as recorded (128 theorems)" || bad "axiom audit"

part "stable_witnesses: 21 of the 29 stable-core points of Prop. stable (simple imaginary pair, rest Hurwitz, core Hurwitz, transversality number)"
( cd "$HERE/stable_witnesses" && lean CexWitness.lean > "$OUT/cexwitness.log" 2>&1 ) ; [ "$(grep -c 'does not depend on any axioms' "$OUT/cexwitness.log")" = 26 ] && ! grep -q error "$OUT/cexwitness.log" && ok "CexWitness.lean: 26 axiom-free theorems, no error" || bad "CexWitness.lean"
( cd "$HERE/stable_witnesses" && lean StableCoreWitnessCheck.lean > "$OUT/stablecheck.log" 2>&1 ) ; [ "$(grep -c 'does not depend on any axioms' "$OUT/stablecheck.log")" = 20 ] && ! grep -q error "$OUT/stablecheck.log" && ok "StableCoreWitnessCheck.lean: network pins, forgeries, 20 axiom-free prints" || bad "StableCoreWitnessCheck.lean"

[ $FAIL = 0 ] && echo "LEAN ALL OK" || { echo "LEAN SOME FAILED"; exit 1; }
