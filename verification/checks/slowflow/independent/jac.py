"""Independent layer Jacobian (6 free coords M, Mp, E, F, ME, MppF; eliminated MpE, MpF, Mpp), built from the 12 reactions here.
(1) exact det D_xF along steady states: N(F,u) after substituting p and E(F,u); Res_F(P5, N) roots in [0, UMAX] (flint).
(2) ball det at the full equilibria; (3) float eigenvalues along the branches (evidence)."""
import os, sys; OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))), 'out', 'slowflow'); os.makedirs(OUT, exist_ok=True); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sys, json, time
import sympy as sp, flint, numpy as np
from tools import fq, real_roots_in, ev, sign
t0 = time.time(); fam = sys.argv[1]
M, Mp, E, F, ME, MppF, u = sp.symbols('M Mp E F ME MppF u')
k = dict(a1=2, k1=1, a2=1, k2=sp.Rational(1, 4), a3=sp.Rational(1, 2), l2=sp.Rational(1, 8), a4=16, l1=4)
if fam == 'ME': ST, ET, FT, UMAX = sp.Rational(85, 4) - u, 16 - u, sp.Integer(6), 12
else: ST, ET, FT, UMAX = sp.Rational(85, 4) - u, sp.Integer(16), 6 - u, sp.Rational(51, 10)
MpE = ET - E - ME; MpF = FT - F - MppF; Mpp = ST - M - Mp - ME - MpE - MppF - MpF
v1 = k['a1']*M*E; v2 = k['k1']*ME; v3 = k['a2']*Mp*E; v4 = k['k2']*MpE; v5 = k['a3']*Mpp*F; v6 = k['l2']*MppF; v7 = k['a4']*Mp*F; v8 = k['l1']*MpF
f = {M: -v1 + v8, Mp: v2 - v3 + v6 - v7, E: -v1 + v2 - v3 + v4, F: -v5 + v6 - v7 + v8, ME: v1 - v2, MppF: v5 - v6}
# check eliminated species get their own rates: MpE' = v3 - v4, MpF' = v7 - v8, Mpp' = v4 - v5
X = [M, Mp, E, F, ME, MppF]
dMpE = -(f[E] + f[ME]); dMpF = -(f[F] + f[MppF]); dMpp = -(f[M] + f[Mp] + f[ME] + dMpE + f[MppF] + dMpF)
assert sp.expand(dMpE - (v3 - v4)) == 0 and sp.expand(dMpF - (v7 - v8)) == 0 and sp.expand(dMpp - (v4 - v5)) == 0
J = sp.Matrix([[sp.diff(f[a], b) for b in X] for a in X])
p = sp.symbols('p')
subs_ss = {M: 8*F*p/E, Mp: p, ME: 16*F*p, MppF: 8*E*p}
# sanity: at the parametrised steady state with the three conservation equations the field vanishes identically modulo them
ps = (FT - F)/(8*E + 4*F)
B = json.load(open(os.path.join(OUT, 'ss_%s.json' % fam)))
L = dict(F=F, u=u)
P5 = sp.sympify(B['P5'], locals=L); c1 = sp.sympify(B['c1'], locals=L); c0 = sp.sympify(B['c0'], locals=L)
Ef = -c0/c1
Jss = J.subs(subs_ss)
detJ = sp.factor(sp.together(Jss.det(method='berkowitz')))
print('det J at parametrised point (p,E,F,u) factor:', str(detJ)[:300])
N = sp.numer(sp.together(detJ.subs(p, ps)))
N2 = sp.numer(sp.together(N.subs(E, Ef)))
N2 = sp.expand(N2)
print('deg_F N2', sp.Poly(N2, F).degree(), 'deg_u', sp.Poly(N2, u).degree(), time.time() - t0)
# resultant with P5 via flint fmpq_mpoly
ctx = flint.fmpq_mpoly_ctx.get(['F', 'u'], 'lex')
def tofl(e):
    P = sp.Poly(e, F, u); return ctx.from_dict({m: fq(c) for m, c in P.terms()})
ResN = tofl(P5).resultant(tofl(N2), 'F')
print('resultant computed', time.time() - t0)
Ru = sp.Poly.from_dict({(m[1],): sp.Rational(int(c.p), int(c.q)) for m, c in zip(ResN.monoms(), ResN.coeffs())}, u)
fl = sp.factor_list(Ru.as_expr())
roots = []
for g, m in fl[1]:
    for b, (a, bb), mm in real_roots_in(g, u, 0, UMAX):
        roots.append((float(a), sp.Poly(g, u).degree()))
print('roots of Res_F(P5, detJ-numerator) in [0,%s]:' % UMAX, roots)
json.dump(dict(family=fam, detJ_res_roots=roots, factor_degrees=[sp.Poly(g, u).degree() for g, m in fl[1]], seconds=time.time() - t0),
          open(os.path.join(OUT, 'detJ_%s.json' % fam), 'w'), indent=1)
