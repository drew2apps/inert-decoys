"""Exact check of Lemma 0 bounds: ME/MpE decoy w/k_on <= (16-u)^2 - 2u (ME, MpE <= E_T - u = 16 - u; Z = 16 - u);
MppF decoy: MppF <= F_T - u = 6 - u, so w/k_on <= (6-u)(16-u) - 2u. kappa_off/kappa_on = (1/74)/(1/148) = 2."""
import os, sys; OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))), 'out', 'slowflow'); os.makedirs(OUT, exist_ok=True); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp, json
u = sp.symbols('u')
assert sp.Rational(1, 74) / sp.Rational(1, 148) == 2
r1 = sp.solve(sp.expand((16 - u)**2 - 2*u), u); r2 = sp.solve(sp.expand((6 - u)*(16 - u) - 2*u), u)
out = dict(ME_roots=[str(r) for r in r1], ME_Ustar=str(min(r1)), ME_Ustar_float=float(min(r1)),
           ME_negative_on=(str(min(r1)), '16'), ME_check=bool(sp.simplify(min(r1) - (17 - sp.sqrt(33))) == 0),
           MppF_roots=[str(r) for r in r2], MppF_Ustar=str(min(r2)), MppF_Ustar_float=float(min(r2)),
           MppF_check=bool(sp.simplify(min(r2) - (12 - 4*sp.sqrt(3))) == 0),
           MppF_Ustar_below_51over10=bool(min(r2) < sp.Rational(51, 10)), MppF_max_u=6, MppF_bigger_root_gt_6=bool(max(r2) > 6),
           ME_bigger_root_gt_16=bool(max(r1) > 16))
print(json.dumps(out, indent=1)); json.dump(out, open(os.path.join(OUT, 'absorb.json'), 'w'), indent=1)
