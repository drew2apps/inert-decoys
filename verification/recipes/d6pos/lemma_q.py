# Lemma Q: if Q = (lam^2 + w2) * S with S of degree n-2 (generic coefficients), then Delta_{n-1}(Q) = 0 and
# q_n * Delta_{n-3}(Q) = w2 * Delta_{n-2}(Q), as polynomial identities. Checked for n = 6 and 7.
import sympy as sp
lam,w2=sp.symbols('lam w2')
def hurwitz(c,k):
    n=len(c)-1
    return sp.Matrix(k,k,lambda i,j: c[2*(j+1)-(i+1)] if 0<=2*(j+1)-(i+1)<=n else 0).det(method='berkowitz')
for n in (6,7):
    s=sp.symbols(f's0:{n-1}')
    S=sum(s[i]*lam**(n-2-i) for i in range(n-1))
    c=sp.Poly(sp.expand((lam**2+w2)*S),lam).all_coeffs()
    d1=sp.expand(hurwitz(c,n-1)); d2=sp.expand(c[n]*hurwitz(c,n-3)-w2*hurwitz(c,n-2))
    print('n =',n,'Delta_{n-1} == 0:',d1==0,'; q_n Delta_{n-3} - w2 Delta_{n-2} == 0:',d2==0)
