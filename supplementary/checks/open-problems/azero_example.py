"""Exact network-level a=0 counterexample (independent verification). Species X=S0,S1,S2,S3, total conserved."""
import sympy as sp
lam,t,u=sp.symbols('lambda t u')
rx=[((1,1,0,1),(2,1,0,0)),((1,0,1,0),(2,0,0,0)),((1,0,0,1),(0,1,0,1)),((1,0,0,0),(0,1,0,0)),((0,2,0,0),(0,0,2,0)),
    ((0,0,1,1),(0,0,0,2)),((0,0,1,1),(0,1,0,1)),((0,1,0,1),(0,0,1,1))]
v=[sp.Rational(s) for s in "1282009/1000000 1241071/500000 748263/250000 771099/1000000 1763267/1000000 1282009/1000000 34073/62500 156557/200000".split()]
h=[sp.Rational(s) for s in "7539/500000 1727/500000 2183/500000 2822643/1000000".split()]
n=4; N=sp.Matrix([[z[i]-y[i] for y,z in rx] for i in range(n)]); Y=sp.Matrix([[y[i] for y,z in rx] for i in range(n)])
assert N*sp.Matrix(v)==sp.zeros(n,1) and all(x>0 for x in v+h) and N.rank()==3
x=[1/hi for hi in h]; k=[v[j]/sp.prod([x[i]**rx[j][0][i] for i in range(n)]) for j in range(len(rx))]
# Jacobian from the ODE itself (not the convex formula), as a cross-check
xs=sp.symbols('x0:4'); f=N*sp.Matrix([k[j]*sp.prod([xs[i]**rx[j][0][i] for i in range(n)]) for j in range(len(rx))])
sub=dict(zip(xs,x)); assert all(sp.simplify(e.subs(sub))==0 for e in f)
J=f.jacobian(xs).subs(sub); J=sp.Matrix(J)
print('J_XX =',J[0,0])
p=sp.Poly(sp.cancel((lam*sp.eye(4)-J).det()/lam),lam).all_coeffs(); JX=J[1:,1:]; r=sp.Poly((lam*sp.eye(3)-JX).det(),lam).all_coeffs()
P,R=p[1:],r[1:]; print('p=',[sp.N(c,8) for c in P],' r=',[sp.N(c,8) for c in R])
print('roots p:',[sp.N(z,6) for z in sp.Poly(p,lam).nroots()])
A=R[0]+t*(P[0]-R[0]);B=R[1]+t*(P[1]-R[1]);C=R[2]+t*(P[2]-R[2]);D=sp.Poly(sp.expand(A*B-C),t)
print('a=',P[0]-R[0],' b=',sp.N(P[1]-R[1]),' Delta2(t)=',[sp.N(c) for c in D.all_coeffs()],' nonneg roots:',[z for z in D.real_roots() if z>=0])
Q=sp.Poly((P[2]-P[0]*u)*(R[2]-R[0]*u)+u*(P[1]-u)*(R[1]-u),u); L=sp.Poly((P[1]-u)*(R[2]-R[0]*u)-(P[2]-P[0]*u)*(R[1]-u),u)
uu=None
for e in range(-12,4):
    for m in range(1,10):
        c=sp.Rational(m)*sp.Rational(10)**e
        if Q.eval(c)<0 and L.eval(c)>0: uu=c;break
    if uu: break
print('witness u=omega^2 =',uu)
w=sp.sqrt(uu); pw=sp.expand(sum(P[2-i]*(sp.I*w)**i for i in range(3))+(sp.I*w)**3); rw=sp.expand(sum(R[2-i]*(sp.I*w)**i for i in range(3))+(sp.I*w)**3)
z=sp.expand(pw*sp.conjugate(rw)); re,im=sp.re(z),sp.im(z); rr2=sp.expand(rw*sp.conjugate(rw))
be=sp.radsimp(w*(-re)/im); al=sp.radsimp(im/rr2*(be**2+w**2)/w)
print('alpha=',sp.N(al),' beta=',sp.N(be))
# full extended Jacobian (core + XZ + Z), kon chosen in (0,beta/x_X)
kon=be/(2*x[0]); koff=be-kon*x[0]; z0=al/kon
Je=sp.zeros(6,6); Je[:4,:4]=J
g=[0]*6; g[0]=kon*z0; g[5]=kon*x[0]; g[4]=-koff     # flux kon*x_X*z - koff*c ; vars (x0..x3, XZ, Z)
for i,s in [(0,-1),(5,-1),(4,1)]:
    for j in range(6): Je[i,j]+=s*g[j]
chi=sp.expand((lam*sp.eye(6)-Je).det())
val=sp.N(chi.subs(lam,sp.I*w),30); print('|chi_ext(i omega)| =',sp.N(sp.Abs(val),5),' (scale',sp.N(abs(chi.subs(lam,1)),3),')')
print('exact zero:',sp.simplify(sp.radsimp(sp.expand(chi.subs(lam,sp.I*w))))==0)
