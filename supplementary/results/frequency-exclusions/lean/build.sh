#!/bin/bash
# Sequential build, one lean process at a time. Usage: ./build.sh (Lean 4.24 core, no Mathlib)
set -e; ulimit -s unlimited 2>/dev/null || true
cd "$(dirname "$0")"; L=${LEAN:-lean}; mkdir -p build
for m in SignLib Nets NineLits NineA6 NineA5 S11Clamp S11Limit; do
  s=$(date +%s); r=$(./memrun.sh build/$m.log env LEAN_PATH=build $L -o build/$m.olean $m.lean); echo "$m $(( $(date +%s) - s )) s $r"; grep -q "exit=0" build/$m.log || { cat build/$m.log; exit 1; }
done
LEAN_PATH=build $L S11Forge.lean && echo "S11 clamp forgeries refused"
LEAN_PATH=build $L S11ForgeLimit.lean && echo "S11 limit forgeries refused"
LEAN_PATH=build $L S11Audit.lean > build/audit.log 2>&1; cat build/audit.log
if LEAN_PATH=build $L S11Flip.lean >/dev/null 2>&1; then echo "FLIP ACCEPTED (bad)"; exit 1; else echo "flip rejected (good)"; fi
