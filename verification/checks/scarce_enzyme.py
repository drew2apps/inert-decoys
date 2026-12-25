"""Proposition "scarce-enzyme certificate": for the paper's rate constants, no periodic orbit for E_T/S_T = eps in
(0, eps*], eps* = 3e-6 (second-order certificate) and eps* = 7e-8 (first-order certificate).

The certificate files (certs/scarce/*.json) hold the weights W of a weighted l1 norm and the tube radii; the verifier
(checks/scarce: outward-rounded interval arithmetic, Taylor jets, vertex/convexity reduction, box subdivision)
re-derives a rigorous upper bound on the logarithmic norm of the second additive compound over every box and must
find it negative everywhere (Bendixson-Muldowney criterion).  Planted controls (must FAIL): eps2x (eps* doubled),
eps1.2x (eps* x 1.2), r3x (tube radius x 3).
usage: python3 -I scarce_enzyme.py second|first|fold [--plant P]
"""
import sys, os, json
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
sys.path.insert(1, os.path.join(ROOT, 'checks', 'scarce'))
from lib import runinfo as RI
import certify as CT, fastcert as FC, fastcert2 as FC2
which = sys.argv[1]
plant = sys.argv[sys.argv.index('--plant') + 1] if '--plant' in sys.argv else None
C = os.path.join(ROOT, 'certs', 'scarce')
fac = {'eps2x': 2.0, 'eps1.2x': 1.2}.get(plant, 1.0)
rs = 3.0 if plant == 'r3x' else 1.0
if which == 'first':
    js, eps = 'paper_eps7e-08.json', 7e-8
    d = json.load(open(os.path.join(C, js))); Pa = CT.rates_arb(CT.PARAMS['paper'])
    v = FC.verify_fast(Pa, d['W'], [r * rs for r in d['rhat']], eps * fac, budget_s=1800)
else:
    js = 'paper_o2_eps3e-06.json' if which == 'second' else 'fold_o2_eps3e-06.json'; eps = 3e-6
    d = json.load(open(os.path.join(C, js))); Pa = CT.rates_arb(CT.PARAMS[js.split('_o2')[0]])
    v = FC2.verify2(Pa, d['W'], [r * rs for r in d['rhat2']], eps * fac, budget_s=1800)
RI.log({k: v[k] for k in ('ok', 'boxes', 'worst_mu_bound', 'failed', 'seconds')})
RI.finish(bool(v['ok']), certificate=js, eps=eps * fac, boxes=v['boxes'], worst_mu_bound=v['worst_mu_bound'], plant=plant)
