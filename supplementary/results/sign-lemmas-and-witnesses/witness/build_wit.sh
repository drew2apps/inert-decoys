#!/bin/bash
# Rebuild and check the 14 full witness certificates one at a time (~1 GB, ~8 s each), then forged tests.
set -e; cd "$(dirname "$0")"; L=${LEAN:-lean}; mkdir -p build
LEAN_PATH=build $L -o build/WitLib.olean WitLib.lean
for net in NINE NINE_R; do for X in M Mp Mpp E F MpE MpF; do f=Wit_${net/_/}_$X
  python3 -I gen_wit.py $net $X > $f.tmp && cmp -s $f.tmp $f.lean && rm $f.tmp || { echo "generator output differs for $f"; exit 1; }
  LEAN_PATH=build $L -o build/$f.olean $f.lean; echo "$f ok"; done; done
LEAN_PATH=build $L WForge.lean && echo "forgeries refused"
if LEAN_PATH=build $L WFlip.lean >/dev/null 2>&1; then echo "FLIP ACCEPTED (bad)"; exit 1; else echo "flip rejected (good)"; fi
