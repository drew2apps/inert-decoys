"""a5, a6 of NINE / NINE_R in convex coordinates via principal minors (own construction), sign patterns,
Lemma A5 identity transported to convex coordinates, ME/MppF identity, NINE_R analogue."""
import sys, itertools, pickle, time; sys.path.insert(0,'.')
from checklib import *
import sympy as S
t0=time.time()
H=S.symbols('hM hMp hMpp hE hF hME hMpE hMppF hMpF',positive=True)
out={}
NETS=(('NINE',NINE_RX),('NINE_R',NINE_R_RX)) if 'full' in sys.argv else (('NINE',NINE_RX),)
for name,rx in NETS:
    N,Y=parse(NINE_SP,rx); E=efms(N)
    C=S.symbols('c1:%d'%(len(E)+1),positive=True)
    v=[sum(c*e[1][e[0].index(j)] for c,e in zip(C,E) if j in e[0]) for j in range(len(rx))]
    M=S.Matrix(9,9,lambda i,j: sum(N[i][r]*v[r]*Y[j][r] for r in range(len(rx))))
    def coeff(k):   # coefficient of l^(9-k) in det(l - M diag(h)) = (-1)^k sum_{|S|=k} det(M_SS) h^S
        tot=0
        for Sset in itertools.combinations(range(9),k):
            d=S.expand(M.extract(list(Sset),list(Sset)).det(method='berkowitz'))
            if d!=0: tot+= d*S.Mul(*[H[i] for i in Sset])
        return S.expand((-1)**k*tot)
    a6=coeff(6); a5=coeff(5); a7=coeff(7)
    assert a7==0, 'expected rank 6'
    out[name]=dict(a5=a5,a6=a6,C=C,v=v)
    gens=list(H)+list(C)
    P6=S.Poly(a6,*gens); P5=S.Poly(a5,*gens)
    print(name,'EFMs',[e[0] for e in E],' a6 terms',len(P6.terms()),'neg',sum(1 for c in P6.coeffs() if c<0),
          ' a5 terms',len(P5.terms()),'neg',sum(1 for c in P5.coeffs() if c<0), '%.0fs'%(time.time()-t0))
    # Lemma A5 transported: C11 = v(M+E->ME)(hM+hE) + (v(ME->Mp+E)+v(ME->M+E)) hME ; C33 likewise for MppF
    ix={r:j for j,r in enumerate(rx)}
    vv=lambda r: v[ix[r]] if r in ix else 0
    C11=vv('M+E>ME')*(H[0]+H[3])+(vv('ME>Mp+E')+vv('ME>M+E'))*H[5]
    C33=vv('Mpp+F>MppF')*(H[2]+H[4])+(vv('MppF>Mp+F')+vv('MppF>Mpp+F'))*H[7]
    P=S.Poly(S.expand(C11*C33*a5-a6*(C11+C33)),*gens)
    print('  A5 identity C11*C33*a5 - a6*(C11+C33): terms',len(P.terms()),'negative',sum(1 for c in P.coeffs() if c<0))
    # clamped determinants r0 = a6|h_X=0
    for i,X in enumerate(NINE_SP):
        A=S.Poly(a6.subs(H[i],0),*gens)
        out[name]['r0_'+X]=(len(A.terms()),sum(1 for c in A.coeffs() if c>0),sum(1 for c in A.coeffs() if c<0))
    print('  r0 sign counts (terms, +, -):',{X:out[name]['r0_'+X] for X in NINE_SP})
    negs=[m for m,c in P6.terms() if c<0]
    print('  negative monomials of a6:',len(negs),' all contain hMpE and hMpF:',all(m[6]>0 and m[8]>0 for m in negs),
          ' contain hMpE:',sum(m[6]>0 for m in negs),' contain hMpF:',sum(m[8]>0 for m in negs))
    for i,q in ((5,H[0]+H[3]),(7,H[2]+H[4])):
        Q=S.Poly(S.expand(q*S.diff(a6,H[i])-a6.subs(H[i],0)),*gens)
        print('  %s: (q) d a6/d h - a6|h=0 : terms %d, negative %d'%(NINE_SP[i],len(Q.terms()),sum(1 for c in Q.coeffs() if c<0)))
pickle.dump({k:{kk:(str(vv) if kk in('a5','a6') else None) for kk,vv in d.items() if kk in ('a5','a6')} for k,d in out.items()},open('a5a6.pkl','wb'))
print('done %.0fs'%(time.time()-t0))
