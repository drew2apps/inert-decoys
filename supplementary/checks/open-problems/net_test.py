"""Exact random rank-3 mass-action networks with conservation laws (X possibly in 2 laws), reversible reactions,
near-fold states. Tests: at saddles with ray hypotheses (A(t)>0, Delta2(t)>0 for t>0) and J_XX<0,
X fires  <=>  r0>0.  Also records J_XX=0 and Definition-only (Delta2 sign change) cases that fire with r0<=0.
python3 -I net_test.py seed nnets"""
import sys, random, itertools, json
import sympy as sp
import numpy as np
from scipy.optimize import linprog
lam,t,u=sp.symbols('lambda t u')
seed=int(sys.argv[1]); NN=int(sys.argv[2]); random.seed(seed); np.random.seed(seed)
def R(a,b): return sp.Rational(random.randint(1,a),random.randint(1,b))
def complexes(n,maxmol):
    out=[]
    for m in range(0,maxmol+1):
        for comb in itertools.combinations_with_replacement(range(n),m):
            v=[0]*n
            for i in comb: v[i]+=1
            out.append(tuple(v))
    return out
def gen_net():
    n=random.choice([4,5,5,6]); c=n-3
    while True:
        Ls=[[random.choice([0,0,1,1,2]) for _ in range(n)] for _ in range(c)]
        if all(any(L[i] for L in Ls) for i in range(n)) and sp.Matrix(Ls).rank()==c: break
    cx=complexes(n,3); val=lambda y: tuple(sum(L[i]*y[i] for i in range(n)) for L in Ls)
    byval={}
    for y in cx: byval.setdefault(val(y),[]).append(y)
    rx=[]
    tries=0
    while len(rx)<random.randint(5,9) and tries<500:
        tries+=1
        y=random.choice([z for z in cx if 1<=sum(z)<=2])
        cand=[z for z in byval[val(y)] if z!=y and sum(z)<=3]
        if not cand: continue
        z=random.choice(cand)
        if (y,z) in rx: continue
        rx.append((y,z))
        if random.random()<0.35 and sum(z)<=2: rx.append((z,y))
    N=sp.Matrix([[z[i]-y[i] for (y,z) in rx] for i in range(n)]); Y=sp.Matrix([[y[i] for (y,z) in rx] for i in range(n)])
    if N.rank()!=3: return None
    LK=N.T.nullspace()   # left kernel basis
    return n,c,rx,N,Y,Ls
def pos_flux(N):
    m=N.shape[1]; Nf=np.array(N.tolist(),dtype=float)
    res=linprog(np.r_[np.zeros(m),-1.0],A_ub=np.c_[-np.eye(m),np.ones(m)],b_ub=np.zeros(m),
                A_eq=np.c_[Nf,np.zeros(Nf.shape[0])],b_eq=np.zeros(Nf.shape[0]),bounds=[(0,1)]*m+[(0,1)])
    if res.status!=0 or res.x[-1]<1e-6: return None
    K=N.nullspace(); Km=np.array([[float(x) for x in k] for k in K]).T
    coef=np.linalg.lstsq(Km,res.x[:m],rcond=None)[0]
    for _ in range(20):
        cc=[sp.Rational(int(round((x+np.random.normal(0,0.1*res.x[-1]))*60)),60) for x in coef]
        v=sum((cc[i]*K[i] for i in range(len(K))),sp.zeros(m,1))
        if all(x>0 for x in v): return v
    return None
def red(poly_expr,k):
    P=sp.Poly(poly_expr,lam); co=P.all_coeffs()
    assert all(x==0 for x in co[len(co)-k:]) if k>0 else True
    return [sp.expand(x) for x in co[:len(co)-k]]   # monic, degree 3 -> [1,A,B,C]
def fires(P,Rr):
    P2,P1,P0=P; R2,R1,R0=Rr
    Q=sp.Poly((P0-P2*u)*(R0-R2*u)+u*(P1-u)*(R1-u),u); L=sp.Poly((P1-u)*(R0-R2*u)-(P0-P2*u)*(R1-u),u)
    if L.is_zero: return False
    pts=sorted({sp.Integer(0)}|{x for x in Q.real_roots() if x>0}|{x for x in L.real_roots() if x>0})
    test=[(pts[i]+pts[i+1])/2 for i in range(len(pts)-1)]+[pts[-1]+1]
    return any(Q.eval(x)<0 and L.eval(x)>0 for x in test)
def ray(P,Rr):
    A=sp.Poly(Rr[0]+t*(P[0]-Rr[0]),t); B=sp.Poly(Rr[1]+t*(P[1]-Rr[1]),t); C=Rr[2]+t*(P[2]-Rr[2])
    D=sp.Poly(sp.expand(A.as_expr()*B.as_expr()-C),t)
    Apos = Rr[0]>=0 and P[0]>0
    Dpos = D.eval(1)>0 and not any(x>0 for x in (D.real_roots() if D.degree()>0 else [])) and (D.degree()==0 or D.LC()>0 or D.degree()==1 and D.LC()>=0)
    # definition-regular along ray: no t>0 with D=0 and B>0
    defreg = not any(x>0 and B.eval(x)>0 for x in (D.real_roots() if D.degree()>0 else []))
    return Apos, Dpos, defreg
stats={'saddle_pairs':0,'hyp_a>0':[0,0,0,0],'a=0_fire_r0<=0':[], 'a>0_defonly_fire_r0<=0':[], 'violations':[],'twolaw_hyp':0,'nearfold_hyp':0}
done=0
while done<NN:
    g=gen_net()
    if g is None: continue
    n,c,rx,N,Y,Ls=g
    v=pos_flux(N)
    if v is None: continue
    done+=1
    LK=sp.Matrix(N.T.nullspace()).reshape(c,n) if c>0 else None
    LKm=sp.Matrix.hstack(*N.T.nullspace()).T
    inlaw=[i for i in range(n) if any(LKm[k,i]!=0 for k in range(c))]
    twolaw=[i for i in range(n) if sum(1 for L in Ls if L[i])>=2]
    M=N*sp.diag(*v)*Y.T
    for s_ in range(6):
        h=[R(30,10) for _ in range(n)]
        if s_>=3:   # near fold: solve p0 = -eps in one h_k
            k=random.randrange(n); hs=sp.Symbol('hs'); hh=list(h); hh[k]=hs
            J=M*sp.diag(*hh); p=red((lam*sp.eye(n)-J).det(method='berkowitz'),c); p0=sp.expand(p[3])
            sol=sp.solve(sp.Eq(p0,-sp.Rational(1,10**random.randint(2,6))),hs)
            if not sol or not sol[0].is_positive: continue
            h[k]=sol[0]
        J=M*sp.diag(*h)
        p=red(sp.expand((lam*sp.eye(n)-J).det(method='berkowitz')),c)
        P=p[1:]
        if P[2]>=0: continue
        for X in inlaw:
            JX=J.copy(); JX.row_del(X); JX.col_del(X)
            r=red(sp.expand((lam*sp.eye(n-1)-JX).det(method='berkowitz')),c-1); Rr=r[1:]
            stats['saddle_pairs']+=1
            a=P[0]-Rr[0]
            if a!=-J[X,X]: print("MISMATCH",a,-J[X,X],P,Rr,c,X); sys.exit()
            Apos,Dpos,defreg=ray(P,Rr)
            f=fires(P,Rr)
            if a>0 and Apos and Dpos:
                k=2*int(bool(Rr[2]>0))+int(bool(f)); stats['hyp_a>0'][k]+=1
                if X in twolaw: stats['twolaw_hyp']+=1
                if s_>=3: stats['nearfold_hyp']+=1
                if bool(f)!=bool(Rr[2]>0): stats['violations'].append(str((rx,v.T.tolist(),h,X)))
            if a==0 and Apos and Dpos and f and Rr[2]<=0: stats['a=0_fire_r0<=0'].append(str((rx,v.T.tolist(),h,X,P,Rr)))
            if a>0 and not Dpos and defreg and f and Rr[2]<=0: stats['a>0_defonly_fire_r0<=0'].append(str((rx,v.T.tolist(),h,X,P,Rr)))
print(json.dumps({k:(v if not isinstance(v,list) or k in('hyp_a>0',) else (len(v),v[:2])) for k,v in stats.items()},indent=1))
