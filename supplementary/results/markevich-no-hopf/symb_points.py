"""check `markevich-no-hopf`: exact Hurwitz-positivity test at E2's points A, B, with the rebinding h_6 deleted / at fitted value."""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from symb import run; from kpts import kpoint
res = {}
for tag, fn in [('A', 'cert_pubtotals_026.json'), ('B', 'cert_near_026.json')]:
    k, _ = kpoint(fn)
    for lab, ov in [('h_6=0', dict(k, h_6='0')), ('fitted', k)]:
        out, _ = run(ov, verbose=False)
        res[tag + ':' + lab] = [(h['k'], h['terms'], h['neg']) for h in out['H']]
        print(tag, lab, res[tag + ':' + lab], flush=True)
json.dump(res, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'symb_points.json'), 'w'), indent=1)
