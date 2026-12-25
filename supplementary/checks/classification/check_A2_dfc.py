"""Exact check of claim (2) on the dual futile cycle (regular, hence Hopf-free for all rate constants).
python3 -I check_A2_dfc.py seed nstates"""
import sys, os, random, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from exact_tools import RI, nR, u, lam, fires_exact
random.seed(int(sys.argv[1])); NS = int(sys.argv[2])
names = ['M','Mp','Mpp','E','F','ME','MpE','MppF','MpF']
R = [({'M':1,'E':1},{'ME':1}),({'ME':1},{'Mp':1,'E':1}),({'Mp':1,'E':1},{'MpE':1}),({'MpE':1},{'Mpp':1,'E':1}),
     ({'Mpp':1,'F':1},{'MppF':1}),({'MppF':1},{'Mp':1,'F':1}),({'Mp':1,'F':1},{'MpF':1}),({'MpF':1},{'M':1,'F':1})]
n, m = 9, 8
N = sp.zeros(n, m); Y = sp.zeros(m, n)
for j, (a, b) in enumerate(R):
    for s, c in a.items(): N[names.index(s), j] -= c; Y[j, names.index(s)] = c
    for s, c in b.items(): N[names.index(s), j] += c
def redp(J):
    c = J.charpoly(lam).all_coeffs()
    assert all(x == 0 for x in c[-3:])
    return c[:-3]
def slit_hits(p, r):
    Rq, Iq = RI(p, r)
    # |r(iw)|^2 as poly in u
    _, _ = None, None
    Rabs, _z = RI(r, r)  # r conj r: real part = |r|^2, imag 0
    S = sp.Poly(Rq.as_expr() - Rabs.as_expr(), u)
    if Iq.is_zero:
        return 'I==0'
    hits = 0
    for rt in Iq.real_roots():
        if rt <= 0: continue
        val = sp.N(S.as_expr().subs(u, rt), 50)
        if abs(val) < 1e-40: return 'degenerate'
        if val < 0: hits += 1
    return hits
cnt = collections.Counter(); hits = 0; fires_low = 0; fires_other = 0; viol = []
for it in range(NS):
    a = sp.Rational(random.randint(1, 60), random.randint(1, 60)); b = sp.Rational(random.randint(1, 60), random.randint(1, 60))
    v = [a, a, b, b, b, b, a, a]
    h = [sp.Rational(random.randint(1, 80), random.randint(1, 80)) for _ in range(n)]
    M0 = N * sp.diag(*v) * Y
    p = redp(M0 * sp.diag(*h))
    for X in range(n):
        h2 = list(h); h2[X] = 0
        r = redp(M0 * sp.diag(*h2))
        p0, r0 = p[-1], r[-1]
        if p0 == 0 or r0 == 0: cnt['zero'] += 1; continue
        W = p[-2]*r0 - p0*r[-2]
        sh = slit_hits(p, r)
        if sh != 0: viol.append((it, X, sh))
        d = nR(r) - nR(p)
        f = fires_exact(p, r)
        key = (int(sp.sign(p0*r0)), int(sp.sign(W)), d, f)
        cnt[key] += 1
        # theorem predictions
        ok = (d in (-1, 0, 1)) and ((d == 0) == (p0*r0 > 0)) and (p0*r0 > 0 or W == 0 or ((d == -1) == (W > 0)))
        if not ok: viol.append((it, X, 'pattern', key))
print('counts (sign p0r0, sign W, dnR, fires):', dict(cnt))
print('violations:', viol[:10], len(viol))
