"""Interval (arb) helpers: evaluation of sympy expressions on balls, interval Newton and 2D Krawczyk."""
import flint, sympy as sp
from flint import arb
def ev(expr, env):
    """Evaluate a sympy expression with arb values (rationals converted exactly)."""
    def rec(e):
        if e.is_Integer: return arb(int(e))
        if e.is_Rational: return arb(int(e.p))/int(e.q)
        if e.is_Symbol: return env[e.name]
        if e.is_Add:
            s = arb(0)
            for a in e.args: s += rec(a)
            return s
        if e.is_Mul:
            s = arb(1)
            for a in e.args: s *= rec(a)
            return s
        if e.is_Pow and e.exp.is_Integer:
            b = rec(e.base); n = int(e.exp)
            return b**n if n >= 0 else 1/(b**(-n))
        raise ValueError(e)
    return rec(expr)
class Fn:
    """Compiled polynomial/rational function of named variables (sympy -> python code on arb)."""
    def __init__(self, expr, vars_):
        self.vars = [str(v) for v in vars_]
        self.f = sp.lambdify(vars_, expr, modules=[{'Rational': None}, 'math'])
        self.expr = expr
    def __call__(self, *a):
        return ev(self.expr, dict(zip(self.vars, a)))
def ball(lo, hi):
    lo, hi = arb(lo), arb(hi)
    return (lo + hi)/2 + arb(0, ((hi - lo)/2).mid() + (hi - lo).rad())
def contains_strict(outer, inner):
    return (inner.lower() > outer.lower()) and (inner.upper() < outer.upper())
def newton1(F, dF, X, maxit=40):
    """Interval Newton on X (an arb ball); returns refined ball with a unique zero, or None."""
    for _ in range(maxit):
        m = arb(X.mid())
        d = dF(X)
        if d.contains(0): return None
        N = m - F(m)/d
        if contains_strict(X, N):
            if N.rad() >= X.rad()*0.999: return N
            X = N
        else:
            I = N.intersection(X) if N.overlaps(X) else None
            if I is None: return None
            X = I
    return X if contains_strict(X, m - F(m)/dF(X)) else None
