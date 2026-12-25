"""Helpers: exact root isolation (sympy, rational intervals) and arb ball evaluation (python-flint)."""
import os, sys; OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))), 'out', 'slowflow'); os.makedirs(OUT, exist_ok=True); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp, flint
flint.ctx.prec = 400

def fq(x):
    x = sp.Rational(x); return flint.fmpq(int(x.p), int(x.q))

def ball_from_interval(a, b):
    return flint.arb(fq(a)).union(flint.arb(fq(b)))

def real_roots_in(poly_expr, var, lo, hi, eps=sp.Rational(1, 10**80)):
    """Exact isolation of the distinct real roots of a univariate rational polynomial in [lo, hi]; returns (ball, (a,b), mult)."""
    P = sp.Poly(poly_expr, var)
    if P.degree() <= 0: return []
    out = []
    for (a, b), m in P.intervals(inf=lo, sup=hi, eps=eps):
        out.append((ball_from_interval(a, b), (sp.Rational(a), sp.Rational(b)), m))
    return out

def ev(poly_expr, gens, vals):
    """Evaluate a polynomial (sympy expr in gens) at arb/fmpq values, exactly term by term in ball arithmetic."""
    P = sp.Poly(poly_expr, *gens)
    acc = flint.arb(0)
    for mon, c in P.terms():
        t = flint.arb(fq(c))
        for v, k in zip(vals, mon):
            if k: t = t * v ** k
        acc += t
    return acc

def sign(b, what=''):
    if b > 0: return 1
    if b < 0: return -1
    raise AssertionError('sign not certified: %s %s' % (what, b))
