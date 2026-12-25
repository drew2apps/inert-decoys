"""LP certificate (study `sign-lemmas-and-witnesses`): find Q, S with nonnegative coefficients (Q != 0) such that Q*W + p0*S has only
nonnegative coefficients and is nonzero (Markevich, published constants, decoy on X). Then at every saddle (p0 < 0)
Q W = P - p0 S > 0, so W > 0. Exact rational re-check after the LP."""
import sys, os, itertools, pickle, time
import numpy as np, sympy as sp
from scipy.optimize import linprog
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
Xn = sys.argv[1]; dQ = int(sys.argv[2]); dS = int(sys.argv[3])
cache = os.path.join(HERE, 'mk_polys_%s.pkl' % Xn)
M, E, F = sp.symbols('M E F', positive=True)
if os.path.exists(cache):
    p0, W = pickle.load(open(cache, 'rb'))
else:
    import mk_exact as mx   # noqa (runs nothing on import? it does: guard below)
p0 = sp.Poly(p0, M, E, F); W = sp.Poly(W, M, E, F)
mons = lambda d: [m for m in itertools.product(range(d + 1), repeat=3) if sum(m) <= d]
Qm, Sm = mons(dQ), mons(dS)
# result coefficients: linear in unknowns
cols = []; keys = {}
def add(dct, poly, sh, j):
    for m, c in poly.terms():
        mm = tuple(a + b for a, b in zip(m, sh)); keys.setdefault(mm, len(keys)); dct.append((keys[mm], j, float(c)))
ent = []
for j, sh in enumerate(Qm): add(ent, W, sh, j)
for j, sh in enumerate(Sm): add(ent, p0, sh, len(Qm) + j)
nv = len(Qm) + len(Sm); nk = len(keys)
A = np.zeros((nk, nv))
for i, j, c in ent: A[i, j] += c
# scale rows
sc = np.abs(A).max(1); sc[sc == 0] = 1; A = A / sc[:, None]
# constraints: A z >= 0 ; sum Q = 1 ; z >= 0 ; maximise min slack t: A z - t >= 0 on rows (t <= 1)
c = np.zeros(nv + 1); c[-1] = -1
Aub = np.hstack([-A, np.ones((nk, 1))]); bub = np.zeros(nk)
Aeq = np.zeros((1, nv + 1)); Aeq[0, :len(Qm)] = 1
res = linprog(c, A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=[1], bounds=[(0, None)] * nv + [(None, 1)], method='highs')
print(Xn, 'dQ', dQ, 'dS', dS, 'status', res.status, 't', None if res.status else res.x[-1])
if res.status == 0 and res.x[-1] >= -1e-12:
    z = res.x[:-1]
    qs = [Fr(v).limit_denominator(10 ** 6) if v > 1e-9 else Fr(0) for v in z]
    Q = sum(sp.Rational(q.numerator, q.denominator) * M ** m[0] * E ** m[1] * F ** m[2] for q, m in zip(qs[:len(Qm)], Qm))
    Sx = sum(sp.Rational(q.numerator, q.denominator) * M ** m[0] * E ** m[1] * F ** m[2] for q, m in zip(qs[len(Qm):], Sm))
    P = sp.Poly(sp.expand(Q * W.as_expr() + p0.as_expr() * Sx), M, E, F)
    neg = sum(1 for cf in P.coeffs() if cf < 0)
    print('exact recheck: P terms', len(P.coeffs()), 'negative', neg, 'Q terms', len(sp.Poly(Q, M, E, F).coeffs()), 'S terms', len(sp.Poly(Sx, M, E, F).coeffs()) if Sx != 0 else 0)
    if neg == 0 and P.coeffs():
        pickle.dump(dict(Q=str(Q), S=str(Sx)), open(os.path.join(HERE, 'mk_cert_%s.pkl' % Xn), 'wb'))
        open(os.path.join(HERE, 'mk_cert_%s.txt' % Xn), 'w').write('Q = %s\nS = %s\n' % (Q, Sx))
