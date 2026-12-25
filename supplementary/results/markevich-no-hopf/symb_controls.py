"""check `markevich-no-hopf`: exact Hurwitz positivity (H1..H7 all-positive coefficients?) at E2 point A or B with one reverse step deleted.
usage: python3 -I symb_controls.py A|B"""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from symb import run; from kpts import kpoint
tag = sys.argv[1]; fn = {'A': 'cert_pubtotals_026.json', 'B': 'cert_near_026.json'}[tag]
k, _ = kpoint(fn); res = {}
for nm in ['k_1', 'k_3', 'h_1', 'h_3', 'h_4']:   # = report's k1, k4, k7, k10, k12 (0-based extraction indices)
    out, _ = run(dict(k, **{nm: '0'}), verbose=False)
    res[nm + '=0'] = [h['neg'] for h in out['H']]
    print(tag, nm + '=0', 'negative coeffs in H1..H7:', res[nm + '=0'], flush=True)
json.dump(res, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'symb_controls_%s.json' % tag), 'w'), indent=1)
