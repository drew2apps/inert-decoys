"""Exact Hopf-crossing certificate along a fixed-flux family h_j = t (x_j = 1/t), all rate constants positive.

Liu (1994): if a_s > 0, H_1..H_{s-2} > 0 and H_{s-1} = 0 at t*, the reduced characteristic polynomial has exactly
one pair of purely imaginary roots and all other roots in the open left half-plane; d H_{s-1}/dt != 0 at t* gives a
transversal crossing. Coefficients a_i(t) are affine in t; H_k(t) are polynomials of degree <= k, obtained exactly
by interpolation. Positivity on a closed rational interval is checked by exact real-root counting (sympy).
"""
import sys, json
from fractions import Fraction as Fr
import sympy as sp
sys.path.insert(0, __import__('os').path.dirname(__file__))
import nlib as L

T = sp.Symbol('t')

def coeffs_at(net, x, v, j, t, c):
    xx = list(x); xx[j] = 1 / Fr(t)
    k = L.rates(net, xx, v)
    return L.reduced(L.charpoly_full(L.jac(net, xx, k)), c)

def polys(net, x, v, j, c):
    """exact a_i(t) (affine) and H_k(t) as sympy polys in t = h_j."""
    h0 = 1 / Fr(x[j])
    pts = [h0 * Fr(q, 7) for q in range(3, 3 + 2 * len(x) + 4)]
    A = [coeffs_at(net, x, v, j, t, c) for t in pts]
    s = len(A[0]) - 1
    a_polys = [sp.interpolate([(sp.Rational(t.numerator, t.denominator), sp.Rational(a[i].numerator, a[i].denominator))
                               for t, a in zip(pts[:2], A[:2])], T) for i in range(s + 1)]
    # check affinity at all points
    for t, a in zip(pts, A):
        for i in range(s + 1):
            assert a_polys[i].subs(T, sp.Rational(t.numerator, t.denominator)) == sp.Rational(a[i].numerator, a[i].denominator)
    # H_k(t) has degree <= k: exact values at k+1 rational points (flint determinants), then interpolate
    import nlib as LL
    def Hvals(t):
        a = [Fr(sp.Rational(p.subs(T, t)).p, sp.Rational(p.subs(T, t)).q) for p in a_polys]
        return LL.hurwitz(a)
    npts = s + 1
    tp = [sp.Rational(int(h0.numerator) * (q + 5), int(h0.denominator) * 7) for q in range(npts)]
    vals = [Hvals(t) for t in tp]
    Hs = []
    for k in range(1, s):
        pts = [(t, sp.Rational(v[k - 1].numerator, v[k - 1].denominator)) for t, v in zip(tp[:k + 1], vals[:k + 1])]
        Pk = sp.Poly(sp.interpolate(pts, T), T)
        for t, v in zip(tp, vals):   # check on the remaining points
            assert Pk.eval(t) == sp.Rational(v[k - 1].numerator, v[k - 1].denominator)
        Hs.append(Pk)
    return [sp.Poly(p, T) for p in a_polys], Hs

def no_root_in(p, lo, hi):
    if p.degree() <= 0: return p.as_expr() != 0
    return p.count_roots(lo, hi) == 0 and p.eval(lo) != 0 and p.eval(hi) != 0

def certify(net, x, v, j, c, lo, hi):
    lo, hi = sp.Rational(lo), sp.Rational(hi)
    a, Hs = polys(net, x, v, j, c)
    s = len(a) - 1
    Hm = Hs[-1]  # H_{s-1}
    res = dict(s=s, j=net['sp'][j])
    res['as_pos'] = no_root_in(a[s], lo, hi) and a[s].eval(lo) > 0
    res['H_low_pos'] = all(no_root_in(Hs[k], lo, hi) and Hs[k].eval(lo) > 0 for k in range(s - 2))
    res['sign_change'] = (Hm.eval(lo) * Hm.eval(hi) < 0) and Hm.count_roots(lo, hi) == 1
    dH = Hm.diff(T)
    res['transversal'] = no_root_in(dH, lo, hi)
    res['Hm_degree'] = Hm.degree()
    res['Hm'] = str(Hm.as_expr())
    res['ok'] = all(res[k] for k in ('as_pos', 'H_low_pos', 'sign_change', 'transversal'))
    return res, a, Hs
