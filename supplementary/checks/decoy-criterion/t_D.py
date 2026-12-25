"""Theorem D: symbolic algebra + exact fold-state checks from reactions; reading dx_X/d(inject X) = r0/p0;
inspect double-zero points whose other roots are not stable."""
import sys, json, random; sys.path.insert(0,'.')
from checklib import *
import sympy as S, numpy as np
p0,p1,r0,r1,s=S.symbols('p0 p1 r0 r1 s')
P0=r0+s*(p0-r0); P1=r1+s*(p1-r1); ss=S.solve(P0,s)[0]
print('s* =',ss,'; p1(s*)*(r0-p0) - W =',S.simplify(P1.subs(s,ss)*(r0-p0)-(p1*r0-p0*r1)))
rng=random.Random(99); n_ok=0; n=0; rd=[]
for rx in (NINE_RX,NINE_R_RX):
    N,Y=parse(NINE_SP,rx); E=efms(N)
    Wc=[[1,1,1,0,0,1,1,1,1],[0,0,0,1,0,1,1,0,0],[0,0,0,0,1,0,0,1,1]]
    assert all(sum(Wc[a][i]*N[i][r] for i in range(9))==0 for a in range(3) for r in range(len(rx)))
    while n<400:
        x=[Fr(2)**rng.randint(-6,6) for _ in NINE_SP]; cs=[Fr(2)**rng.randint(-6,6) for _ in E]
        v=[sum(c*m[1][m[0].index(j)] for c,m in zip(cs,E) if j in m[0]) for j in range(len(rx))]
        J=jac(N,Y,v,x); p=strip(berkowitz(J),3)
        for i,X in enumerate(NINE_SP):
            r=strip(berkowitz(minor(J,i)),2)
            # reading: inject species X, follow steady-state branch: J dx = 0, Wc dx = Wc e_X
            A=S.Matrix([[S.Rational(J[a][b].numerator,J[a][b].denominator) for b in range(9)] for a in range(9)]+Wc)
            bvec=S.Matrix([0]*9+[Wc[a][i] for a in range(3)])
            sol=(A.T*A).LUsolve(A.T*bvec); assert A*sol==bvec
            rd.append(bool(sp_eq:= (sol[i]-S.Rational((r[0]/p[0]).numerator,(r[0]/p[0]).denominator))==0))
            if p[0]*r[0]<0:
                st=r[0]/(r[0]-p[0]); x2=list(x); x2[i]=x[i]/st
                k2=[v[q]/np.prod([x2[sp_]**Y[sp_][q] for sp_ in range(9)]) for q in range(len(rx))]
                fl=[k2[q]*np.prod([x2[sp_]**Y[sp_][q] for sp_ in range(9)]) for q in range(len(rx))]
                steady=all(sum(N[a][q]*fl[q] for q in range(len(rx)))==0 for a in range(9)) and all(t>0 for t in k2)
                pf=strip(berkowitz(jac(N,Y,fl,x2)),3)
                W=p[1]*r[0]-p[0]*r[1]
                n+=1; n_ok+=int(bool(steady) and bool(pf[0]==0) and bool(pf[1]*(r[0]-p[0])==W) and bool(pf[1]>0))
    n=0 if rx==NINE_RX else n
print('fold-state checks (steady, a6*=0, W=(r0-p0)p1*, p1*>0):',n_ok,'of',800)
print('reading (first 400 states x 9 per net subsample) dx_X/d(inject X) == r0/p0 exactly:',sum(rd),'of',len(rd))
d=json.load(open('dich_NINE_2_9.json'))['dz_unstable'][0]
x=[Fr(t) for t in d['x']]; cs=[Fr(t) for t in d['c']]; N,Y=parse(NINE_SP,NINE_RX); E=efms(N)
v=[sum(c*m[1][m[0].index(j)] for c,m in zip(cs,E) if j in m[0]) for j in range(8)]
J=jac(N,Y,v,x); i=NINE_SP.index(d['X']); p=strip(berkowitz(J),3); r=strip(berkowitz(minor(J,i)),2)
W=p[1]*r[0]-p[0]*r[1]; al=p[0]**2/W; be=-p[0]*r[0]/W
G=padd(padd([0]+p,[be*c for c in p]),[al*c for c in r])
print('dz-unstable example', d['X'], 'x',d['x'],'c',d['c'],'other roots (float):',np.round(np.roots([float(t) for t in reversed(G[2:])]),6))
