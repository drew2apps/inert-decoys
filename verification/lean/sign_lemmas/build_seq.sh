#!/bin/bash
# Sequential build (one lean process at a time; peak ~3.7 GB for NineA5). Usage: ./build_seq.sh
set -e
cd "$(dirname "$0")"; L=${LEAN:-lean}; mkdir -p build
for m in SignLib Nets NineLits NineCerts NineA6 NineA5 NineSigns NineRSigns0 NineRSigns1 NineRSigns2 NineRSigns3 NineRSigns4 NineRSigns; do
  s=$(date +%s); r=$(./memrun.sh build/$m.log env LEAN_PATH=build $L -o build/$m.olean $m.lean); echo "$m $(( $(date +%s) - s )) s $r"; grep -q "exit=0" build/$m.log || { cat build/$m.log; exit 1; }
done
LEAN_PATH=build $L Forge.lean && echo "forgeries refused"
if LEAN_PATH=build $L Flip.lean >/dev/null 2>&1; then echo "FLIP ACCEPTED (bad)"; exit 1; else echo "flip rejected (good)"; fi
