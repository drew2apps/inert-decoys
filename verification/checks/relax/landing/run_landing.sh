#!/bin/sh
# Full re-run of the fibre-landing certificate (one core, each process under 10 minutes; about 35 minutes in all).
# Order: local exit from each fold -> Lyapunov basins of the landing equilibria -> s-parametrised tube -> time phase.
set -e
cd "$(dirname "$0")"
rm -f ckpt_A.json ckpt_B.json tube_s2_A.status tube_s2_B.status
echo "start $(date -u +%H:%M:%S)"
python3 -I localexit.py   > localexit.log 2>&1
python3 -I basin.py       > basin.log 2>&1
for W in B A; do
  echo "start $W $(date -u +%H:%M:%S)"
  if [ $W = A ]; then SIGF=0.05; else SIGF=0.01; fi
  SSTOP=1.0 RFLOOR=0 timeout 590 python3 -I -u tube.py $W 1e-3 5 $SIGF > tube_s_$W.log 2>&1 || true
  grep -q SWITCH tube_s_$W.log || { echo "s-phase to |s|=1 failed for $W"; exit 1; }
  if [ $W = A ]; then STOP=7.6; else STOP=8.3; fi
  ./drive2.sh $W $STOP $SIGF
  grep -q SWITCHED tube_s2_$W.status || { echo "s-phase failed for $W"; exit 1; }
  python3 -I -u tube_t.py $W 0.02 > tube_t_$W.log 2>&1
  grep -q "INSIDE: True" tube_t_$W.log || { echo "time phase failed for $W"; exit 1; }
  echo "done  $W $(date -u +%H:%M:%S)"
done
echo "fibre landing certified for both folds"
