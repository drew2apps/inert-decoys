"""Markevich (BIOMD0000000026) at the PUBLISHED constants, exact in the free variables (M, MAPKK=E, MKP3=F) (study `sign-lemmas-and-witnesses`).
p0, p1 (core), r0, r1 (decoy target X clamped) as rational functions of (M, E, F) via Cauchy-Binet in convex form
(J = N diag(v) Y^T diag(1/x)); E_k(J) * prod_s x_s is a polynomial in x; then x = x(M,E,F) (explicit parametrisation;
denominators are powers of F). Output: sign patterns of the numerators (number of terms, number of negative terms)."""
import json, sys, os, itertools, math, time
from fractions import Fraction as Fr
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from thmD import from_extraction, mats
S, rx = from_extraction('BIOMD0000000026')
d = json.load(open(os.path.join(HERE, '..', '..', '..', 'data', 'extraction.json')))['BIOMD0000000026']
k = [sp.Rational(r['k']) for r in d['reactions']]
N, Y = mats(S, rx); n, nr = len(S), len(rx)
def det(M):
    if not M: return 1
    if len(M) == 1: return M[0][0]
    t = 0
    for j, a in enumerate(M[0]):
        if a: t += (-1) ** j * a * det([row[:j] + row[j + 1:] for row in M[1:]])
    return t
def Ek_times_prodx(kk, excl=None):
    """dict: exponent tuple over x (len n) -> sympy Rational coefficient, of E_kk(J_restricted) * prod_{s in species set} x_s"""
    sps = [s for s in range(n) if s != excl]
    out = {}
    for Sset in itertools.combinations(sps, kk):
        for R in itertools.combinations(range(nr), kk):
            dy = det([[Y[s][r] for r in R] for s in Sset])
            if not dy: continue
            dn = det([[N[s][r] for r in R] for s in Sset])
            if not dn: continue
            e = [0] * n
            for r in R:
                for s in range(n): e[s] += Y[s][r]
            for s in sps:
                if s not in Sset: e[s] += 1
            c = dn * dy * math.prod([k[r] for r in R])
            out[tuple(e)] = out.get(tuple(e), 0) + c
    return {m: c for m, c in out.items() if c != 0}
M, E, F = sp.symbols('M E F', positive=True)
k1, k_1, k2, k3, k_3, k4, h1, h_1, h2, h3, h_3, h4, h_4, h5, h6, h_6 = k
ME = k1 * M * E / (k_1 + k2); MpF = k2 * ME / h5; Mp = MpF * (h_4 + h5) / (h4 * F)
MpE = k3 * Mp * E / (k_3 + k4); MppF = k4 * MpE / h2; Mpp = MppF * (h_1 + h2) / (h1 * F)
Xd = (h2 * MppF + h_3 * Mp * F) / h3; MF = (h5 * MpF + h_6 * M * F) / h6
xv = dict(M=M, Mp=Mp, Mpp=Mpp, MAPKK=E, MKP3=F, M_MAPKK=ME, Mp_MAPKK=MpE, Mpp_MKP3=MppF, Mp_MKP3_dep=Xd, Mp_MKP3=MpF, M_MKP3=MF)
X = [sp.together(xv[s]) for s in S]
def subst(poly):
    expr = 0
    for e, c in poly.items():
        expr += c * sp.Mul(*[X[s] ** e[s] for s in range(n) if e[s]])
    num = sp.Poly(sp.numer(sp.together(sp.expand(expr * F ** 12))), M, E, F)
    return num
def pattern(P):
    co = P.coeffs(); return dict(terms=len(co), negative=sum(1 for c in co if c < 0))
t0 = time.time()
res = {}
P8 = Ek_times_prodx(8); P7 = Ek_times_prodx(7)
print('core E8, E7 monomials in x:', len(P8), len(P7), '%.0fs' % (time.time() - t0), flush=True)
p0 = subst(P8); p1 = subst({m: -c for m, c in P7.items()})       # p0 = +E8, p1 = -E7 (times prod x, F^12)
res['p0'] = pattern(p0); res['p1'] = pattern(p1)
print('p0', res['p0'], 'p1', res['p1'], flush=True)
for Xn in sys.argv[1:] or ['M_MKP3', 'Mp_MAPKK', 'Mp_MKP3']:
    xi = S.index(Xn)
    R8 = Ek_times_prodx(8, xi); R7 = Ek_times_prodx(7, xi)
    # r_X: clamped (n-1)x(n-1); r0 = E8(J^X), r1 = -E7(J^X); multiply by prod_{s != X} x_s (positive)
    r0 = subst(R8); r1 = subst({m: -c for m, c in R7.items()})
    res[Xn] = dict(r0=pattern(r0))
    print(Xn, 'r0', res[Xn], '%.0fs' % (time.time() - t0), flush=True)
    # W = p1 r0 - p0 r1 (the common positive factors differ: p's carry prod_all x, r's prod_{s!=X} x; W sign via
    # W' = (p1 r0 - p0 r1) with both p's scaled by x_X relative to r's -> same positive factor, sign unchanged)
    Wp = sp.Poly(sp.expand(p1.as_expr() * r0.as_expr() - p0.as_expr() * r1.as_expr()), M, E, F)
    res[Xn]['W'] = pattern(Wp)
    import pickle; pickle.dump((p0.as_expr(), Wp.as_expr()), open(os.path.join(HERE, 'mk_polys_%s.pkl' % Xn), 'wb'))
    print(Xn, 'W', res[Xn]['W'], flush=True)
json.dump({kk: v for kk, v in res.items()}, open(os.path.join(HERE, 'mk_exact.json'), 'w'), indent=1)
