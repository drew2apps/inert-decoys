"""Does Definition-regularity along the ray (no nonzero imaginary root of p_t for t>0, exactly one unstable root)
suffice, with a>0, p0<0, r0<0?  Exact rational search."""
import random, sympy as sp, sys
from fractions import Fraction as F
u,t=sp.symbols('u t')
def fires(P,R):
    P2,P1,P0=P; R2,R1,R0=R
    Q=sp.Poly((P0-P2*u)*(R0-R2*u)+u*(P1-u)*(R1-u),u)
    L=sp.Poly((P1-u)*(R0-R2*u)-(P0-P2*u)*(R1-u),u)
    pts=sorted({sp.Integer(0)}|{x for x in Q.real_roots() if x>0}|{x for x in L.real_roots() if x>0})
    test=[(pts[i]+pts[i+1])/2 for i in range(len(pts)-1)]+[pts[-1]+1]
    for x in test:
        if Q.eval(x)<0 and L.eval(x)>0: return x
    return None
def defreg_ray(P,R):
    A=R[0]+t*(P[0]-R[0]); B=R[1]+t*(P[1]-R[1]); C=R[2]+t*(P[2]-R[2])
    D=sp.Poly(sp.expand(A*B-C),t)
    # imaginary root at t>0 iff D(t)=0 and B(t)>0
    for x in (D.real_roots() if D.degree()>0 else []):
        if x>0 and sp.Poly(B,t).eval(x)>0: return False
    return True
def hurw_ray(P,R):
    A=sp.Poly(R[0]+t*(P[0]-R[0]),t); B=R[1]+t*(P[1]-R[1]); C=R[2]+t*(P[2]-R[2])
    D=sp.Poly(sp.expand(A.as_expr()*B-C),t)
    if any(A.eval(x)<=0 for x in [sp.Rational(1,10**9),1,10**9]): return False
    if any(x>0 for x in (D.real_roots() if D.degree()>0 else [])): return False
    return D.eval(1)>0 and D.eval(10**9)>0
random.seed(int(sys.argv[1]) if len(sys.argv)>1 else 3)
def rr(): return sp.Rational(random.randint(1,300),random.randint(1,30))
hits=[];n=0;acc=0
for _ in range(4000):
    # sample via roots of p (one positive) to stay in the nR=1 regime, then r
    mu=rr(); n1=rr(); n2=rr()
    P=[sp.expand(-(mu-n1-n2)), mu*(-n1)+mu*(-n2)+n1*n2, mu*n1*n2*(-1)]   # (l-mu)(l+n1)(l+n2)
    P=[-(mu-n1-n2), -mu*n1-mu*n2+n1*n2, -mu*n1*n2]
    a=rr(); R=[P[0]-a, P[1]-random.choice([-1,1])*rr(), -rr()]
    if not defreg_ray(P,R): continue
    acc+=1
    x=fires(P,R)
    if x is not None:
        hits.append((P,R,x,hurw_ray(P,R)))
        if len(hits)>=5: break
print('accepted',acc,'hits',len(hits))
for h in hits: print(h)
