#!/bin/sh
# Conjecture 33(b), case D6 > 0 (X = M in DFC): Delta5 of Q_t = r + t*lam*D is positive on {D6 > 0}.
# The region is covered by three exact charts (charts.py): P2 (e >= 0), P1a (hMpp < hE), P1b (hMpp > hE, e < 0);
# each chart polynomial (Delta5 times positive denominators) is checked to have only positive coefficients,
# also on the chart boundaries listed in BND, slice by slice in t, with an exact spot check of every slice.
# About 30 minutes on one core, peak memory about 1 GB. Run from this folder.
set -e
python3 -I lemma_q.py | tee lemma_q.log
! grep -q False lemma_q.log
python3 -I build.py DFC M
python3 -I chart_signs.py | tee chart_signs.log
grep -q "ALL POSITIVE" chart_signs.log
grep -q "c0 identity: c0 = hMpE\*hMpF\*e  OK" chart_signs.log
python3 -I delta5_check.py 12 | tee delta5_check.log
grep -q "agrees with Gaussian elimination and resultant" delta5_check.log
BND=w   python3 -I chart_check.py P2 5      | tee p2.log
BND=sig,z python3 -I chart_check.py P1a 5   | tee p1a.log
BND=z   python3 -I chart_check.py P1b 5 a,b | tee p1b.log
for f in p2.log p1a.log p1b.log; do
  grep -q "TOTAL terms [1-9][0-9]* negative 0" $f
  ! grep -q "negative [1-9]" $f
  grep -q "^  t^(0" $f
  grep -q "^  t^(5" $f
done
echo "CI OK (case D6 > 0)"
