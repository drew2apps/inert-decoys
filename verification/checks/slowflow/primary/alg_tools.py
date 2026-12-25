"""Exact/rigorous helpers: cofactor pseudo-remainder sequence, arb evaluation, root isolation."""
import os, sys; OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))), 'out', 'slowflow'); os.makedirs(OUT, exist_ok=True); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp, flint
from fractions import Fraction
flint.ctx.prec = 400
u, p = sp.symbols('u p')
def deg1_combination(A, B):
    """Return (r, s, t) with r = s*A + t*B exactly, r of degree 1 in p (coefficients in Z[u]), via a
    pseudo-remainder sequence with tracked cofactors; identity re-checked by expansion."""
    A = sp.Poly(A, p); B = sp.Poly(B, p)
    r0, s0, t0 = A, sp.Poly(1, p), sp.Poly(0, p)
    r1, s1, t1 = B, sp.Poly(0, p), sp.Poly(1, p)
    if r0.degree() < r1.degree():
        r0, s0, t0, r1, s1, t1 = r1, s1, t1, r0, s0, t0
    while r1.degree() > 1:
        d = r0.degree() - r1.degree() + 1
        lc = r1.LC()
        q, r2 = sp.Poly(r0.as_expr()*lc**d, p).div(r1)
        s2 = sp.Poly(sp.expand(lc**d*s0.as_expr() - q.as_expr()*s1.as_expr()), p)
        t2 = sp.Poly(sp.expand(lc**d*t0.as_expr() - q.as_expr()*t1.as_expr()), p)
        # remove common integer-polynomial content g(u) when it divides everything
        g = sp.gcd_list([c for c in r2.all_coeffs()+s2.all_coeffs()+t2.all_coeffs() if c != 0])
        if g not in (0, 1):
            r2 = sp.Poly(sp.expand(sp.cancel(r2.as_expr()/g)), p)
            s2 = sp.Poly(sp.expand(sp.cancel(s2.as_expr()/g)), p)
            t2 = sp.Poly(sp.expand(sp.cancel(t2.as_expr()/g)), p)
        r0, s0, t0, r1, s1, t1 = r1, s1, t1, r2, s2, t2
    assert r1.degree() == 1
    chk = sp.expand(s1.as_expr()*A.as_expr() + t1.as_expr()*B.as_expr() - r1.as_expr())
    assert chk == 0, 'cofactor identity failed'
    return r1, s1, t1
def to_arb(q):
    q = sp.Rational(q)
    return flint.arb(flint.fmpq(int(q.p), int(q.q)))
def ev(expr, vals):
    """Rigorous arb evaluation of a polynomial/rational expression in p,u at arb values."""
    expr = sp.sympify(expr)
    num, den = sp.fraction(sp.together(expr))
    def evp(e):
        P = sp.Poly(sp.expand(e), p, u)
        tot = flint.arb(0)
        for (i, j), c in P.terms():
            tot += to_arb(c) * vals['p']**i * vals['u']**j
        return tot
    n = evp(num)
    if den == 1: return n
    return n / evp(den)
def real_roots_int(expr, var, lo, hi):
    """Isolated real roots in [lo,hi] of a univariate rational polynomial (rigorous, flint)."""
    P = sp.Poly(expr, var)
    cs = [sp.Rational(c) for c in P.all_coeffs()][::-1]
    L = sp.ilcm(*[c.q for c in cs])
    fp = flint.fmpz_poly([int(c*L) for c in cs])
    out = []
    for r, m in fp.complex_roots():
        if r.imag.is_zero():
            x = r.real
            if x > to_arb(lo) and x < to_arb(hi): out.append((x, m))
            elif not (x < to_arb(lo) or x > to_arb(hi)): raise ValueError('root not separated from interval end')
    return out
def sgn(x):
    if x > 0: return 1
    if x < 0: return -1
    raise ValueError('sign undetermined: %s' % x)
