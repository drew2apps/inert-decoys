"""check `frequency-exclusions`: exact re-decision (rationals) of every hunt optimum whose float margin is >= 0.
ME (zeta mode): exact sign of K1(0) = d5 b6 - d6 b5 and exact existence of u > 0 with K1 > 0 and G1 < 0
(sympy real-root isolation of K1, G1 in u; test points between roots). M (line mode) analogous on zeta / fold."""
import os, sys, glob, json; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from fractions import Fraction as Fr
import checklib as L
u = sp.Symbol('u')
def polys(b, d):
    Re = b[6] - b[4]*u + b[2]*u**2 - u**3; Ro = b[5] - b[3]*u + b[1]*u**2
    De = d[6] - d[4]*u + d[2]*u**2; Do = d[5] - d[3]*u + d[1]*u**2
    return sp.expand(Do*Re - De*Ro), sp.expand(Re*De + u*Ro*Do)
def exists_both(f, g):     # exists u > 0 with f > 0 and g < 0 ?
    pts = sorted({r for p in (f, g) if sp.Poly(p, u).degree() > 0 for r in sp.Poly(p, u).real_roots() if r > 0}, key=lambda r: float(r))
    cands = [sp.Rational(1, 10**30)] if not pts else []
    if pts:
        cands.append(pts[0] / 2)
        for a, b in zip(pts, pts[1:]): cands.append((a + b) / 2)
        cands.append(pts[-1] + 1)
    cands = cands + [sp.Rational(1, 10**30)]
    return any(f.subs(u, c) > 0 and g.subs(u, c) < 0 for c in cands)
ok = True
for fn in sorted(glob.glob(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'hunt_*.json'))):
    D = json.load(open(fn))
    if D['mode'] == 'ctrl' or D['best'] < -1e-9: continue
    G, a = L.coeffs(D['net']); Vs = list(L.H) + list(G['c'])
    xs = {v: sp.Rational(Fr(x).numerator, Fr(x).denominator) for v, x in zip(Vs, D['x'])}
    b, d = L.bd(a, D['X']); b = [sp.expand(p.xreplace(xs)) for p in b]; d = [sp.expand(p.xreplace(xs)) for p in d]
    K1, G1 = polys(b, d)
    fires = exists_both(K1, G1)
    tf = -b[6] / d[6] if d[6] != 0 else None
    a5f = (b[5] + tf * d[5]) if tf is not None else None
    print(os.path.basename(fn), D['X'], 'b6', sp.sign(b[6]), 'd6', sp.sign(d[6]), 'K1(0)', sp.sign(K1.subs(u, 0)),
          'a5(t_f)>0' if a5f is not None and a5f > 0 else a5f, 'zeta in open Q2 for some u>0:', fires)
    ok &= not fires
print('RECHECK', 'no firing' if ok else 'FIRING FOUND')
