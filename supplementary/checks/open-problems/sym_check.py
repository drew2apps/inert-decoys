"""Independent symbolic re-derivation of the rank-3 decoy dichotomy."""
import sympy as sp
lam,al,be,t,w=sp.symbols('lambda alpha beta t omega')
R2,R1,R0,a,b,c=sp.symbols('R2 R1 R0 a b c',real=True)
P2,P1,P0=R2+a,R1+b,R0+c
p=lam**3+P2*lam**2+P1*lam+P0; r=lam**3+R2*lam**2+R1*lam+R0
# (0) rank-one update: char poly of extended Jacobian from scratch, n=5 generic numeric J with 2 conservation laws, X in both
import random
random.seed(7)
def ext_check(trial):
    n=5
    # conservation laws: rows L1=(1,1,0,1,0), L2=(1,0,1,0,1): X=species 0 lies in both
    L=sp.Matrix([[1,1,0,1,0],[1,0,1,0,1]])
    K=L.T.nullspace()  # not used
    S=sp.Matrix.hstack(*L.nullspace())   # basis of S (3 vectors)
    M=sp.Matrix(3,n,lambda i,j: sp.Rational(random.randint(-9,9),random.randint(1,5)))
    J=S*M   # image in S: left kernel contains L
    al_,be_=sp.Rational(random.randint(1,9),7),sp.Rational(random.randint(1,9),5)
    # extended: variables core(5), XZ, Z ; flux f = kon x z - koff c linearised = al*xi_X + kon x_X*zeta - koff*eta
    kon=sp.Rational(1,3); xX=sp.Rational(random.randint(1,9),4)
    koff=be_-kon*xX
    if koff<=0: return None
    Je=sp.zeros(n+2,n+2); Je[:n,:n]=J
    grad=sp.zeros(1,n+2); grad[0,0]=al_; grad[0,n+1]=kon*xX; grad[0,n]=-koff
    for i,sgn in [(0,-1),(n+1,-1),(n,1)]: Je[i,:]+=sgn*grad
    chi=sp.Poly(sp.expand((lam*sp.eye(n+2)-Je).det()),lam)
    # reduced: p from det(lam-J)=lam^2 p ; r from J^X (delete row/col 0): det = lam^{c-1} r = lam r
    pp=sp.Poly(sp.expand((lam*sp.eye(n)-J).det()),lam); assert all(x==0 for x in pp.all_coeffs()[-2:])
    pp=sp.Poly(sp.cancel(pp.as_expr()/lam**2),lam)
    JX=J[1:,1:]; rr=sp.Poly(sp.expand((lam*sp.eye(n-1)-JX).det()),lam); assert rr.all_coeffs()[-1]==0
    rr=sp.Poly(sp.cancel(rr.as_expr()/lam),lam)
    G=sp.expand((lam+be_)*pp.as_expr()+al_*rr.as_expr())
    # extended has c_ext = 3 conservation laws (L1,L2 with XZ added, and Z+XZ)
    return sp.expand(chi.as_expr()-lam**3*G)==0
res=[ext_check(i) for i in range(6)]; print('rank-one update with X in two laws:',res); assert all(x in (True,None) for x in res) and any(res)
# (1) quartic coefficients and Hurwitz minors
G=sp.Poly(sp.expand((lam+be)*p+al*r),lam); g4,g3,g2,g1,g0=G.all_coeffs(); assert g4==1
D2=sp.expand(g3*g2-g1); D3=sp.expand(D2*g1-g0*g3**2)
Delta2_1=sp.expand(P2*P1-P0)
claim=Delta2_1+al*(b+R2*P2)+be*P2**2+al*be*(P2+R2)+be**2*P2+al**2*R2
print('D2 identity:',sp.expand(D2-claim)==0)
# (2) G(i w)=0  <=>  w^2=g1/g3 and D3=0 (g3>0)
Gi=sp.expand(G.as_expr().subs(lam,sp.I*w)); re,im=sp.re(Gi),sp.im(Gi)
re=sp.expand(w**4-g2*w**2+g0); im=sp.expand(-g3*w**3+g1*w)
assert sp.expand(Gi-(re+sp.I*im))==0
u=g1/g3; print('elim identity:',sp.simplify((u**2-g2*u+g0)*g3**2-(-D3))==0)
# (3) Delta2 along ray, leading coeff ab
A_t=R2+t*a; B_t=R1+t*b; C_t=R0+t*c
print('Delta2(t) coeffs in t:',sp.Poly(sp.expand(A_t*B_t-C_t),t).all_coeffs())
# (4) fold identity: L(0)=P1R0-P0R1 = (R0-P0)*B(t*)
ts=R0/(R0-P0); print('fold identity:',sp.simplify((P1*R0-P0*R1)-(R0-P0)*B_t.subs(t,ts))==0)
# (5) Orlando for cubic: AB-C = -(l1+l2)(l1+l3)(l2+l3)
l1,l2,l3=sp.symbols('l1 l2 l3'); cub=sp.Poly(sp.expand((lam-l1)*(lam-l2)*(lam-l3)),lam).all_coeffs()
print('Orlando cubic:',sp.expand(cub[1]*cub[2]-cub[3]+(l1+l2)*(l1+l3)*(l2+l3))==0)
# (6) what g0<0 requires: r0<=0 is enough (beta*p0 <0); r0=0 boundary included
print('with r0=0: g0 =',sp.expand(g0.subs(R0,0)))
# (7) small-u expansion of Phi: Re(p rbar)(0)=P0R0, Im/omega (0)=L(0)
