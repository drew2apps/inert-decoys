#!/bin/bash
# Sanity flips: each file states a FALSE certificate fact and must be rejected (exit 1).
# Flip2's failure message is huge; with the default 8 MB stack Lean aborts while explaining it (exit 134).
# An unlimited stack plus --tstack lets the decide error surface normally (exit 1, about 8 s).
cd "$(dirname "$0")/.." || exit 2
ulimit -s unlimited 2>/dev/null
for f in forge_flips/Flip1.lean forge_flips/Flip2.lean; do
  lake env lean --tstack=4000000 "$f" >/dev/null 2>&1; e=$?
  echo "$f exit=$e"; [ "$e" = 1 ] || bad=1
done
[ -z "$bad" ] && echo "FLIPS OK (both rejected with exit 1)" || { echo "FLIPS FAILED"; exit 1; }
