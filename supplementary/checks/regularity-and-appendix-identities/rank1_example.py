"""Rank-one example: A+2X->3X (k1), X->A (k2), A->X (k3), a + x = T. dx/dt = k1 a x^2 - k2 x + k3 a.
Search small rationals for three steady states in (0, T)."""
import sympy as sp, itertools
x = sp.Symbol('x')
for k2, k3, T in itertools.product([sp.Rational(a, 1) for a in range(1, 13)], [sp.Rational(1, b) for b in (2, 4, 8, 10, 20)], range(2, 13)):
    f = sp.expand((T-x)*x**2 - k2*x + k3*(T-x))
    roots = [r for r in sp.Poly(f, x).real_roots() if 0 < r < T]
    if len(roots) == 3:
        print('k1=1, k2=%s, k3=%s, T=%s' % (k2, k3, T), [float(r) for r in roots], [float(sp.diff(f, x).subs(x, r)) for r in roots]); break
