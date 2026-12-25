"""Independent re-check (sympy, no flint, no clib/qlib) of the study `frequency-exclusions` certificates cert_*.json.
Reactions are typed again here; J = N diag(v) Y^T diag(h), v = sum of cycle weights c_j over the cycles containing the
reaction (NINE: cycle 1 = reactions 1,2,7,8; cycle 2 = 3,4,5,6; NINE_R adds the four binding/unbinding 2-cycles).
Reduced characteristic polynomial lambda^6 + a1 lambda^5 + ... + a6 (three conservation laws -> factor lambda^3).
b_k = a_k|_{h_X=0}, d_k = d a_k / d h_X. For each certificate checks over Q:
 sigma >= 0 nonzero, P := sigma*T - mu*C has no negative coefficient and P != 0."""
import json, sys, glob
import sympy as sp

SPEC = ['M', 'Mp', 'Mpp', 'E', 'F', 'ME', 'MpE', 'MppF', 'MpF']
RX = [(['M', 'E'], ['ME']), (['ME'], ['Mp', 'E']), (['Mp', 'E'], ['MpE']), (['MpE'], ['Mpp', 'E']),
      (['Mpp', 'F'], ['MppF']), (['MppF'], ['Mp', 'F']), (['Mp', 'F'], ['MpF']), (['MpF'], ['M', 'F'])]
CYC = [[0, 1, 6, 7], [2, 3, 4, 5]]
RX_R = RX + [(['ME'], ['M', 'E']), (['MpE'], ['Mp', 'E']), (['MppF'], ['Mpp', 'F']), (['MpF'], ['Mp', 'F'])]
CYC_R = CYC + [[0, 8], [2, 9], [4, 10], [6, 11]]
CACHE = {}


def coeffs(net):
    if net in CACHE: return CACHE[net]
    rx, cyc = (RX, CYC) if net == 'NINE' else (RX_R, CYC_R)
    H = sp.symbols(['h' + s for s in SPEC], positive=True)
    C = sp.symbols(['c%d' % (j + 1) for j in range(len(cyc))], positive=True)
    n, nr = len(SPEC), len(rx)
    N = sp.zeros(n, nr); Y = sp.zeros(n, nr)
    for r, (re, pr) in enumerate(rx):
        for s in re: N[SPEC.index(s), r] -= 1; Y[SPEC.index(s), r] += 1
        for s in pr: N[SPEC.index(s), r] += 1
    v = [sum(C[j] for j, mode in enumerate(cyc) if r in mode) for r in range(nr)]
    J = N * sp.diag(*v) * Y.T * sp.diag(*H)
    lam = sp.Symbol('lam')
    cp = J.charpoly(lam)            # Berkowitz
    allc = cp.all_coeffs()           # [1, c1, ..., c9]
    assert all(sp.expand(x) == 0 for x in allc[7:]), 'expected three conservation laws'
    a = [sp.expand(x) for x in allc[:7]]
    CACHE[net] = (H, C, a)
    return CACHE[net]


def build(net, X, target):
    H, C, a = coeffs(net); hX = H[SPEC.index(X)]
    b = [sp.expand(x.subs(hX, 0)) for x in a]; d = [sp.expand(sp.diff(x, hX)) for x in a]
    m = 6
    T = {'G': a[5] ** 2 + hX * (a[4] * d[6] - a[5] * d[5]), 'a5': a[5], 'b5': b[5], 'd5': d[5],
         'Lam': b[5] * d[5] - b[6] * d[4]}[target]
    Cn = {'G': a[6], 'a5': a[6], 'b5': b[6], 'd5': d[6], 'Lam': d[6]}[target]
    return H, C, sp.expand(T), Cn


def check(fn):
    D = json.load(open(fn)); net, X, target = D['net'], D['X'], D['target']
    H, C, T, Cn = build(net, X, target)
    V = list(H) + list(C) + [sp.Symbol('u')]
    mono = lambda e: sp.Mul(*[v ** k for v, k in zip(V, e)])
    sig = sum(sp.Rational(v) * mono(e) for e, v in D['sigma'])
    mu = sum(sp.Rational(v) * mono(e) for e, v in D['mu'])
    P = sp.Poly(sp.expand(sig * T - mu * Cn), *V)
    neg = sum(1 for c in P.coeffs() if c < 0)
    sok = all(sp.Rational(v) > 0 for _, v in D['sigma']) and len(D['sigma']) > 0
    ok = neg == 0 and not P.is_zero and sok
    print(fn, net, X, target, 'P terms', len(P.coeffs()), 'negative', neg, 'OK' if ok else 'FAIL', flush=True)
    return ok


if __name__ == '__main__':
    files = sys.argv[1:] or sorted(glob.glob('cert_*.json'))
    oks = [check(f) for f in files]
    sys.exit(0 if all(oks) else 1)
