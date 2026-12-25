import sympy as sp, json
# ---- Lemma Q, own implementation: Hurwitz via explicit matrix with a_{2j-i}, LU-free det (sympy det 'bareiss')
lam,w2=sp.symbols('lam w2')
def H(c,k):
    n=len(c)-1
    return sp.Matrix(k,k,lambda i,j: c[2*(j+1)-(i+1)] if 0<=2*(j+1)-(i+1)<=n else 0)
for n in (6,7):
    s=sp.symbols(f's0:{n-1}')
    S=sum(s[i]*lam**(n-2-i) for i in range(n-1))
    c=sp.Poly(sp.expand((lam**2+w2)*S),lam).all_coeffs()
    dn1=sp.expand(H(c,n-1).det(method='bareiss'))
    dn2=sp.expand(H(c,n-2).det(method='bareiss')); dn3=sp.expand(H(c,n-3).det(method='bareiss'))
    print('LemmaQ n=',n,'Delta_{n-1}==0:',dn1==0,' c_n*Delta_{n-3}-w2*Delta_{n-2}==0:',sp.expand(c[n]*dn3-w2*dn2)==0)
# ---- charts
m=json.load(open('mine_DFC_M.json'))
D6=sp.sympify(m['D'][6]); a,b=sp.symbols('a b')
hMp,hMpp,hE,hF,hME,hMpE,hMppF,hMpF=sp.symbols('hMp hMpp hE hF hME hMpE hMppF hMpF')
D6s=sp.expand(D6/(a**3*b**3)); c1=sp.diff(D6s,hME); c0=sp.expand(D6s-hME*c1)
assert sp.diff(c1,hME)==0
K2=hE*hF*hMp+hE*hF*hMpp+hE*hMp*hMpp+hF*hMp*hMpp
e=hMp*hMppF*(hMpp-hE)-K2
print('c0 == hMpE hMpF e:',sp.expand(c0-hMpE*hMpF*e)==0, ' c1 all coeffs>0:',all(t.as_coeff_Mul()[0]>0 for t in sp.Add.make_args(sp.expand(c1))))
tau,w,sig,z,rho=sp.symbols('tau w sig z rho',positive=True)
neg=lambda E: sum(1 for t in sp.Add.make_args(sp.expand(E)) if t.as_coeff_Mul()[0]<0)
# P2: hMpp=hE+tau, hMppF=(K2+w)/(hMp tau). Inverse: tau=hMpp-hE, w=e.
s2={hMpp:hE+tau, hMppF:(K2.subs(hMpp,hE+tau)+w)/(hMp*tau)}
print('P2: e after subst == w:',sp.simplify(e.subs(s2)-w)==0)
print('P2: hMppF numerator neg terms',neg(sp.fraction(sp.together(s2[hMppF]))[0]))
print('P2: D6s after subst (hME>0) numerator neg terms',neg(sp.fraction(sp.together(D6s.subs(s2)))[0]))
# P1a: hE=hMpp+sig, hME=(z-c0)/c1
sa={hE:hMpp+sig}; c0a=sp.together(c0.subs(sa)); c1a=sp.together(c1.subs(sa))
hMEa=sp.together((z-c0a)/c1a); na,da=sp.fraction(hMEa)
print('P1a: -c0 numerator negative terms',neg(-sp.fraction(c0a)[0]),'c0 denom',sp.fraction(c0a)[1],' hME num/den neg',neg(na),neg(da))
print('P1a: D6s after subst == z:',sp.simplify(D6s.subs(sa).subs(hME,hMEa)-z)==0)
# P1b
sb={hMpp:hE+tau, hMppF:K2.subs(hMpp,hE+tau)/(hMp*tau*(1+rho))}
print('P1b: e after subst == -rho*K2/(1+rho):',sp.simplify(e.subs(sb)+rho*K2.subs(hMpp,hE+tau)/(1+rho))==0)
c0b=sp.together(c0.subs(sb)); c1b=sp.together(c1.subs(sb)); hMEb=sp.together((z-c0b)/c1b); nb,db=sp.fraction(hMEb)
print('P1b: -c0 num neg',neg(-sp.fraction(c0b)[0]),' c0 den neg',neg(sp.fraction(c0b)[1]),' hME num/den neg',neg(nb),neg(db), ' hMppF num/den neg', [neg(q) for q in sp.fraction(sp.together(sb[hMppF]))])
print('P1b: D6s after subst == z:',sp.simplify(D6s.subs(sb).subs(hME,hMEb)-z)==0)
# Inverses on P1b: rho = K2/(hMp*hMppF*tau)-1
