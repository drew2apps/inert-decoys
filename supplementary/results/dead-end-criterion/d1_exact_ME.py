"""Try to certify, for dead ends M+E and Mpp+F on NINE, g0 = -A p0 + B with A, B coefficientwise >= 0 (so that
p0 < 0 forces g0 > 0, G0 < 0, r(0) < 0 for every D* > 0). computed exact, one implementation."""
import sys, itertools, sympy as sp
exec(open('d1_exact_g0.py').read().split("print(base, 's ='")[0].replace("base = sys.argv[1]", "base = sys.argv[1] if len(sys.argv)>1 else 'NINE'"))
def allpos(P):
    P = sp.Poly(sp.expand(P), *h, *c); return all(x >= 0 for x in P.coeffs()), len(P.coeffs())
for X, Yn in [('M', 'E'), ('Mpp', 'F')]:
    i, j = spc.index(X), spc.index(Yn)
    Ja = sp.zeros(n + 1, n + 1); Ja[:n, :n] = J
    u = sp.zeros(n + 1, 1); u[i] -= 1; u[j] -= 1; u[n] += 1
    z = sp.zeros(1, n + 1); z[i] += h[i]; z[j] += h[j]; z[n] -= 1
    r0 = sp.expand((Ja + u * z).charpoly(lam).all_coeffs()[s + 1]); g0 = sp.expand(p0 - r0)
    print(X, Yn, 'g0 =', sp.factor(g0))
    print('p0 =', sp.factor(p0))
    cands = [h[i], h[j], h[i] + h[j]] + [h[k] for k in range(n)]
    for t in cands:
        ok, nt = allpos(g0 + t * p0)
        print('  t =', t, 'g0 + t p0 all >= 0:', ok, nt)
        if ok: break
