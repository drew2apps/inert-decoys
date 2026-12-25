#!/bin/sh
# continue the s-phase for fold $1 from its checkpoint up to |s| = $2, in <10-minute chunks
cd "$(dirname "$0")"
for i in 1 2 3 4 5 6 7 8 9 10; do
  SSTOP=$2 RFLOOR=0 GROW=1.0 TLIM=530 timeout 590 python3 -I -u tube.py $1 1e-3 5 $3 x resume > tube_s2_$1.chunk$i.log 2>&1
  if grep -q SWITCH tube_s2_$1.chunk$i.log; then echo SWITCHED >> tube_s2_$1.status; break; fi
  if ! grep -q CHECKPOINT tube_s2_$1.chunk$i.log; then echo FAILED >> tube_s2_$1.status; break; fi
done
echo DONE >> tube_s2_$1.status
