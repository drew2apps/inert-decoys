#!/bin/bash
set -e; ulimit -s unlimited 2>/dev/null || true
cd "$(dirname "$0")"; L=lean; mkdir -p build
for m in SignLib Nets NineLits NineA6 NineA5 S11Clamp S11Limit; do
  s=$(date +%s); r=$(./memrun.sh build/$m.log env LEAN_PATH=build $L -o build/$m.olean $m.lean); echo "$m $(( $(date +%s) - s )) s $r"; grep -q "exit=0" build/$m.log || { cat build/$m.log; exit 1; }
done
for f in S11Forge S11ForgeLimit CheckForge; do LEAN_PATH=build $L $f.lean && echo "$f: forgeries refused"; done
LEAN_PATH=build $L S11Audit.lean; LEAN_PATH=build $L CheckAudit.lean
for f in S11Flip CheckFlip; do if LEAN_PATH=build $L $f.lean >/dev/null 2>&1; then echo "$f ACCEPTED (bad)"; else echo "$f rejected (good)"; fi; done
