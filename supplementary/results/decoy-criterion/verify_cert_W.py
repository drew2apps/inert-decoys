"""Independent exact check of cert_W_h2.pkl / cert_W_h4.pkl (NINE, X = MpE / MpF).
Recomputes a5, a6 from the 9x9 Jacobian N diag(v) Y^T diag(h) (sympy), splits a6 = A + h_X B, a5 = C + h_X D,
and checks over Q that Q * (D*A - B*C) - (-B) * S has no negative coefficient, Q, S >= 0, Q != 0, A >= 0 (A = r_X(0)).
Then: B < 0 (true at every saddle, since A > 0) => W = h_X (D*A - B*C) > 0.
"""
import os, pickle, sys
from fractions import Fraction as Fr
import sympy as sp

here = os.path.dirname(os.path.abspath(__file__))
names = ['f', 'hM', 'hMp', 'hMpp', 'hE', 'hF', 'h1', 'h2', 'h3', 'h4']
S = sp.symbols(names, positive=True)
f, hM, hMp, hMpp, hE, hF, h1, h2, h3, h4 = S
spc = ['M', 'Mp', 'Mpp', 'E', 'F', 'ME', 'MpE', 'MppF', 'MpF']
ix = {s: i for i, s in enumerate(spc)}
rx = [(['M', 'E'], ['ME'], 1), (['ME'], ['Mp', 'E'], 1), (['Mp', 'E'], ['MpE'], f), (['MpE'], ['Mpp', 'E'], f),
      (['Mpp', 'F'], ['MppF'], f), (['MppF'], ['Mp', 'F'], f), (['Mp', 'F'], ['MpF'], 1), (['MpF'], ['M', 'F'], 1)]
N = sp.zeros(9, 8)
Y = sp.zeros(9, 8)
for j, (re, pr, v) in enumerate(rx):
    for s in re:
        N[ix[s], j] -= 1
        Y[ix[s], j] += 1
    for s in pr:
        N[ix[s], j] += 1
J = N * sp.diag(*[r[2] for r in rx]) * Y.T * sp.diag(hM, hMp, hMpp, hE, hF, h1, h2, h3, h4)
lam = sp.symbols('lam')
co = sp.Poly((lam * sp.eye(9) - J).det(method='berkowitz'), lam).all_coeffs()[::-1]
a6, a5 = sp.expand(co[3]), sp.expand(co[4])
ok_all = True
for var in ('h2', 'h4'):
    path = os.path.join(here, 'cert_W_%s.pkl' % var)
    if not os.path.exists(path):
        continue
    c = pickle.load(open(path, 'rb'))
    h = S[names.index(var)]
    A, B = a6.subs(h, 0), sp.expand(sp.diff(a6, h))
    C, Dd = a5.subs(h, 0), sp.expand(sp.diff(a5, h))
    assert sp.expand(A + h * B - a6) == 0 and sp.expand(C + h * Dd - a5) == 0
    mono = lambda m: sp.Mul(*[s ** e for s, e in zip(S, m)])
    Q = sum(sp.Rational(Fr(v).numerator, Fr(v).denominator) * mono(m) for m, v in c['Q'].items())
    Sx = sum(sp.Rational(Fr(v).numerator, Fr(v).denominator) * mono(m) for m, v in c['S'].items())
    P = sp.Poly(sp.expand(Q * (Dd * A - B * C) + B * Sx), *S)
    neg = sum(1 for cf in P.coeffs() if cf < 0)
    okc = (neg == 0 and all(Fr(v) > 0 for v in c['Q'].values()) and all(Fr(v) > 0 for v in c['S'].values())
           and len(c['Q']) > 0 and all(cf > 0 for cf in sp.Poly(A, *S).coeffs()))
    ok_all &= okc
    print('%s: Q %d terms, S %d terms, P %d terms, %d negative; A = r0 has %d terms, all positive: %s -> %s' % (
        var, len(c['Q']), len(c['S']), len(P.coeffs()), neg, len(sp.Poly(A, *S).coeffs()),
        all(cf > 0 for cf in sp.Poly(A, *S).coeffs()), 'OK' if okc else 'FAIL'))
for var, q in (('h1', hM + hE), ('h3', hMpp + hF)):       # ME, MppF: clamped determinant > 0 forces a6 > 0
    h = S[names.index(var)]
    P = sp.Poly(sp.expand(q * sp.diff(a6, h) - a6.subs(h, 0)), *S)
    neg = sum(1 for cf in P.coeffs() if cf < 0)
    ok_all &= (neg == 0)
    print('%s: (%s) * d a6/d %s - a6|_{%s=0}: %d terms, %d negative -> %s' % (var, q, var, var, len(P.coeffs()), neg, 'OK' if neg == 0 else 'FAIL'))
sys.exit(0 if ok_all else 1)
