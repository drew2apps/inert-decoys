"""Planted-error controls for the algebraic certificates (each must FAIL / be rejected)."""
import os, sys; OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))), 'out', 'slowflow'); os.makedirs(OUT, exist_ok=True); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp, json, flint
from alg_tools import *
A = json.load(open(os.path.join(OUT, 'ss_alg_r.json'))); rs_ = sp.symbols('r')
Q = sp.expand(sp.sympify(A['Q']).subs(rs_, p)); Qr = sp.diff(Q, p)
res = {}
# 1. cofactor identity: corrupt a cofactor -> identity must fail
r1, s1, t1 = deg1_combination(Q, Qr)
bad = sp.expand((s1.as_expr() + sp.Rational(1, 10**30)) * Q + t1.as_expr()*Qr - r1.as_expr())
res['corrupted_cofactor_identity_rejected'] = (bad != 0)
# 2. perturbed model polynomial: discriminant roots in [0,12] move / multiply -> the critical-set check must fail
Qm = Q + p*u/1000
dm = sp.discriminant(Qm, p)
fl = sp.factor_list(sp.Poly(dm, u))[1]
roots = sorted(round(float(x.mid()), 6) for f, m in fl for x, mm in real_roots_int(f.as_expr(), u, 0, 12))
res['perturbed_Q_disc_roots_in_[0,12]'] = roots
res['perturbed_Q_critical_set_differs'] = roots != [6.835755, 7.514719, 8.685742]
# 3. wrong fold location: u1 + 1e-6 is not a fold -> the double-root consistency check must fail
f11 = [sp.sympify(f) for f, m in A['disc']['factors'] if sp.degree(sp.sympify(f), u) == 11][0]
U1 = real_roots_int(f11, u, 0, 12)[0][0] + to_arb(sp.Rational(1, 10**6))
Af = sp.Poly(r1, p).all_coeffs()
a_, b_ = [ev(c, {'p': flint.arb(0), 'u': U1}) for c in Af]
rd = -b_/a_
res['shifted_fold_rejected'] = not (ev(Q, {'p': rd, 'u': U1}).contains(0) and ev(Qr, {'p': rd, 'u': U1}).contains(0))
# 4. sign certification must refuse a ball straddling zero
try:
    sgn(flint.arb(0, 1e-3)); res['sgn_refuses_straddling_ball'] = False
except ValueError:
    res['sgn_refuses_straddling_ball'] = True
print(res)
assert all(v for k, v in res.items() if isinstance(v, bool)), 'a control was NOT rejected'
json.dump(res, open(os.path.join(OUT, 'controls.json'), 'w'), indent=1)
print('ALL CONTROLS REJECTED AS REQUIRED')
