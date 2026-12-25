"""Zeros of a6 on the critical manifold S, exact: resultant of P(q,E) and numerator of a6(state(q,E)) in E.
Shows the fast system is singular on S only at the two folds."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from model import *
import flint
xs = sp.symbols(' '.join('x_' + s for s in names), positive=True)
a6 = sp.sympify(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'a6_core.txt')).read(),
                locals={str(v): v for v in xs})
st = state()
A = sp.numer(sp.together(a6.subs({xs[i]: st[s] for i, s in enumerate(names)})))
A = sp.Poly(sp.expand(A), q, E)
print('a6 on S numerator degrees', A.degree(q), A.degree(E))
Rq = sp.Poly(sp.resultant(P.as_expr(), A.as_expr(), E), q)
flint.ctx.prec = 400
found = []
for fct, m in sp.factor_list(Rq.as_expr())[1]:
    fp = sp.Poly(fct, q)
    if fp.degree() < 1: continue
    for r, mm in flint.fmpz_poly([int(c) for c in fp.all_coeffs()[::-1]]).complex_roots():
        if r.imag.contains(0) and r.real > 0:
            found.append((fp.degree(), r.real.str(30)))
print('positive real q with a resultant zero:', found)
