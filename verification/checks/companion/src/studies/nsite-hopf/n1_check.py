# n = 1 futile cycle, all 4 binding patterns: is H2 = a1 a2 - a3 coefficientwise positive in convex parameters?
import sympy as sp, itertools
S = ['M0','M1','E','F','C','D']; ix = {s:i for i,s in enumerate(S)}
h = sp.symbols('h0:6', positive=True)
f, u1, u2 = sp.symbols('f u1 u2', nonnegative=True)
for pe, pf in itertools.product([0,1],[0,1]):
    R = [({'M0':1,'E':1},{'C':1}, f + u1*pe), ({'C':1},{'M1':1,'E':1}, f),
         ({'M1':1,'F':1},{'D':1}, f + u2*pf), ({'D':1},{'M0':1,'F':1}, f)]
    if pe: R.append(({'C':1},{'M0':1,'E':1}, u1))
    if pf: R.append(({'D':1},{'M1':1,'F':1}, u2))
    J = sp.zeros(6,6)
    for a,b,v in R:
        for s,c in a.items():
            d = v*c*h[ix[s]]
            for s3,c3 in a.items(): J[ix[s3],ix[s]] -= c3*d
            for s3,c3 in b.items(): J[ix[s3],ix[s]] += c3*d
    lam = sp.Symbol('lam')
    co = sp.Poly(J.charpoly(lam).as_expr(), lam).all_coeffs()
    assert all(sp.expand(c)==0 for c in co[4:])
    a1,a2,a3 = [sp.expand(c) for c in co[1:4]]
    H2 = sp.Poly(sp.expand(a1*a2-a3), *h, f, u1, u2)
    neg = [c for c in H2.coeffs() if c < 0]
    print('pattern', (pe,pf), 'a1..a3 nonneg coeffs:', all(c>0 for c in sp.Poly(a1*1+a2+a3,*h,f,u1,u2).coeffs()), 'H2 terms', len(H2.coeffs()), 'negative', len(neg))
