"""Exact decision procedure (written proof statement + exact implementation).
State of NET given by positive x (concentrations) and cycle weights c. Binder X + Z <-> XZ.
 P = R + h_X D (reduced core polynomials; R, D free of h_X). At l = i w, u = w^2:
 Re(P conj R) = R2 + h_X G1, Im(P conj R) = h_X w K1 (R2 = |R|^2, G1 = Re(D conj R), K1 = Im(D conj R)/w).
 Some binder gives +-i w <=> Phi = P/R in open Q2 <=> K1(u) > 0 and Q(u) := R2(u) + h_X G1(u) < 0.
 FIRES <=> exists u > 0 with K1(u) > 0 and Q(u) < 0: decided exactly by isolating the positive real roots of
 K1*Q (sympy, exact rational isolating intervals) and testing one rational point in each cell.
 Core stable on its class <=> reduced core polynomial P is Hurwitz (exact)."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sys, json
from fractions import Fraction as Fr
import sympy as sp
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'decoy-criterion')); import qlib

U = sp.Symbol('u')

def coeffs(net, X, x, c):
    """exact reduced coefficients a (at x), b (h_X -> 0), d = da/dh_X; lists high -> low, a[0] = 1."""
    sp_, rx, cyc = qlib.NETS[net]; N, Y = qlib.matrices(sp_, rx); i = sp_.index(X)
    ncl = len(sp_) - sp.Matrix([[sp.Rational(e) for e in row] for row in N]).rank()   # number of conservation laws
    def red(xx):
        # fix (check `stable-core-firing`): strip exactly ncl zero coefficients (the conservation zeros), never a fold zero.
        v = qlib.fluxes(cyc, c, len(rx)); J = qlib.jac(N, Y, v, xx); p = qlib.charpoly(J)
        assert all(cf == 0 for cf in p[:ncl]), "fewer zero eigenvalues than conservation laws"
        return p[ncl:][::-1]
    hX = 1 / x[i]
    a = red(x); x2 = list(x); x2[i] = x[i] / 2; a2 = red(x2)          # h_X -> 2 h_X
    d = [(q - p) / hX for p, q in zip(a, a2)]; b = [p - hX * dd for p, dd in zip(a, d)]
    return a, b, d, hX

def eo(co):
    m = len(co) - 1
    Pe = sum(sp.Rational(co[k].numerator, co[k].denominator) * (-U) ** ((m - k) // 2) for k in range(m + 1) if (m - k) % 2 == 0)
    Po = sum(sp.Rational(co[k].numerator, co[k].denominator) * (-U) ** ((m - k - 1) // 2) for k in range(m + 1) if (m - k) % 2 == 1)
    return sp.expand(Pe), sp.expand(Po)

def hurwitz(a):
    a = [sp.Rational(e.numerator, e.denominator) for e in a]
    if any(e <= 0 for e in a): return False
    n = len(a) - 1
    for k in range(1, n + 1):
        H = sp.Matrix(k, k, lambda i, j: a[2 * (j + 1) - (i + 1)] if 0 <= 2 * (j + 1) - (i + 1) <= n else 0)
        if H.det() <= 0: return False
    return True

def fires(net, X, x, c, want_w=False):
    a, b, d, hX = coeffs(net, X, x, c)
    Re, Ro = eo(b); De, Do = eo([Fr(0)] + d[1:])
    R2 = sp.expand(Re ** 2 + U * Ro ** 2); G1 = sp.expand(Re * De + U * Ro * Do); K1 = sp.expand(Do * Re - De * Ro)
    Q = sp.expand(R2 + sp.Rational(hX.numerator, hX.denominator) * G1)
    prod = sp.Poly(sp.expand(K1 * Q), U)
    sqf = sp.Poly(sp.quo(prod.as_expr(), sp.gcd(prod.as_expr(), sp.diff(prod.as_expr(), U))), U) if prod.degree() > 0 else prod
    iv = sorted((Fr(int(lo.p), int(lo.q)), Fr(int(hi.p), int(hi.q))) for (lo, hi), _ in sqf.intervals(eps=sp.Rational(1, 10**40)) if hi > 0)
    for (l1, h1), (l2, h2) in zip(iv, iv[1:]):
        assert h1 < l2, 'isolating intervals touch'
    edges = [Fr(0)]
    for lo, hi in iv: edges += [max(lo, Fr(0)), hi]
    big = max(edges) * 2 + 1
    edges.append(big)
    cand = [(edges[j] + edges[j + 1]) / 2 for j in range(0, len(edges) - 1, 2) if edges[j + 1] > edges[j]] + [big]
    Kp, Qp = sp.Poly(K1, U), sp.Poly(Q, U)
    hit = None
    for t in cand:
        tt = sp.Rational(t.numerator, t.denominator)
        if tt <= 0: continue
        if Kp.eval(tt) > 0 and Qp.eval(tt) < 0:
            hit = tt; break
    return dict(fires=hit is not None, u=str(hit) if hit is not None else None, core_stable=hurwitz(a), a6=str(a[-1]), r0=str(b[-1]))

if __name__ == '__main__':
    for fn in sys.argv[1:]:
        dd = json.load(open(fn)); dd = dd if isinstance(dd, list) else [dd]
        for it in dd:
            w = it.get('witness', it); net, X = w['net'], w['X']
            sp_, rx, cyc = qlib.NETS[net]; n = len(sp_)
            x = [Fr(v) for v in w['x'][:n]]; k = [Fr(v) for v in w['k'][:len(rx)]]
            N, Y = qlib.matrices(sp_, rx)
            v = []
            for r in range(len(rx)):
                f = k[r]
                for s in range(n): f *= x[s] ** Y[s][r]
                v.append(f)
            c = [v[next(r for r in mode if all(r not in o for o in cyc if o is not mode))] for mode in cyc]
            print(fn, net, X, fires(net, X, x, c))
