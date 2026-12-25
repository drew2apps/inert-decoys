"""Second implementation check: a5, a6 from cb.py (Cauchy-Binet) equal sympy's Berkowitz char poly of the 9x9
symbolic Jacobian, for NINE and NINE_R (study `sign-lemmas-and-witnesses`)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp, cb
ok = True
for net in ('NINE', 'NINE_R'):
    V, a6 = cb.coeff(net, 6); _, a5 = cb.coeff(net, 5)
    S = sp.symbols(V); nflux = len(V) - 9; hs = S[nflux:]
    _, N, Y, flux = cb.net(net)
    v = [sum(c * sp.Mul(*[s ** e for s, e in zip(S, m)]) for m, c in fl.items()) for fl in flux]
    J = sp.Matrix(N) * sp.diag(*v) * sp.Matrix(Y).T * sp.diag(*hs)
    lam = sp.symbols('lam'); co = sp.Poly((lam * sp.eye(9) - J).det(method='berkowitz'), lam).all_coeffs()
    for k, a in ((5, a5), (6, a6)):
        d = {m: int(c) for m, c in sp.Poly(sp.expand(co[k]), *S).terms()}
        print(net, 'a%d' % k, len(a), 'terms; equal to Berkowitz:', d == a); ok &= (d == a)
    print(net, 'a7..a9 zero:', all(sp.expand(co[k]) == 0 for k in (7, 8, 9)))
sys.exit(0 if ok else 1)
