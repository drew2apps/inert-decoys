import sympy as sp
lam,t,u=sp.symbols('lambda t u')
P=[sp.Rational(3841,312),sp.Rational(-36469,624),sp.Rational(-697,4)]; R=[sp.Rational(20015,7176),sp.Rational(127019,624),sp.Rational(-25,4)]
p=lam**3+P[0]*lam**2+P[1]*lam+P[2]; r=lam**3+R[0]*lam**2+R[1]*lam+R[2]
print('roots p:',[sp.N(x,6) for x in sp.Poly(p,lam).nroots()])
A=R[0]+t*(P[0]-R[0]);B=R[1]+t*(P[1]-R[1]);C=R[2]+t*(P[2]-R[2]);D=sp.Poly(sp.expand(A*B-C),t)
print('a=',P[0]-R[0],' Delta2(t)=',D.as_expr(),' pos roots',[sp.N(x) for x in D.real_roots() if x>0],
      ' B at those:',[sp.N(B.subs(t,x)) for x in D.real_roots() if x>0])
print('A(t)>0 on [0,inf):',R[0]>0 and P[0]>0)
Q=(P[2]-P[0]*u)*(R[2]-R[0]*u)+u*(P[1]-u)*(R[1]-u); L=(P[1]-u)*(R[2]-R[0]*u)-(P[2]-P[0]*u)*(R[1]-u)
for uu in [sp.Rational(k,10) for k in range(1,40)]:
    if Q.subs(u,uu)<0 and L.subs(u,uu)>0:
        w=sp.sqrt(uu); Phi=sp.expand(p.subs(lam,sp.I*w)/r.subs(lam,sp.I*w)); Phi=sp.nsimplify(Phi)
        ph=sp.expand(sp.radsimp(p.subs(lam,sp.I*w)*sp.conjugate(r.subs(lam,sp.I*w))))
        re,im=sp.re(ph),sp.im(ph)
        be=w*(-re)/im; al=(im/(r.subs(lam,sp.I*w)*sp.conjugate(r.subs(lam,sp.I*w))))*(be**2+w**2)/w
        al=sp.radsimp(sp.expand(al)); be=sp.radsimp(be)
        G=sp.expand((lam+be)*p+al*r)
        print('u=',uu,' alpha=',sp.N(al),' beta=',sp.N(be),' |G(i w)|=',sp.N(sp.Abs(sp.expand(G.subs(lam,sp.I*w))),20)); break
