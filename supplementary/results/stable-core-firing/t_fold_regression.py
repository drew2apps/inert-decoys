""" regression test for the check `stable-core-firing` fold-state bug in c_decide.py.
Build exact fold states by Theorem D (x_X -> x_X / s*, s* = r0/(r0 - p0)) from random NINE states with p0*r0 < 0;
at a fold a6 = 0, so the core is NOT Hurwitz: c_decide must report core_stable False and a6 = 0."""
import os, sys, random; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import c_decide, qlib
random.seed(11); n_ok = n = 0
for net in ('NINE', 'NINE_R'):
    sp_, rx, cyc = qlib.NETS[net]
    tries = 0
    while tries < 400 and n < (6 if net == 'NINE' else 12):
        tries += 1
        x = [Fr(2) ** random.randint(-4, 4) for _ in sp_]; c = [Fr(2) ** random.randint(-4, 4) for _ in cyc]
        X = random.choice(sp_)
        a, b, d, hX = c_decide.coeffs(net, X, x, c); p0, r0 = a[-1], b[-1]
        if not (p0 * r0 < 0): continue
        s = r0 / (r0 - p0); i = sp_.index(X); xf = list(x); xf[i] = x[i] / s
        res = c_decide.fires(net, X, xf, c); n += 1
        ok = (Fr(res['a6']) == 0) and (res['core_stable'] is False); n_ok += ok
        if not ok: print('FAIL', net, X, res)
print(f"fold-state regression: {n_ok}/{n} report a6 = 0 and core_stable False")
sys.exit(0 if n_ok == n and n > 0 else 1)
