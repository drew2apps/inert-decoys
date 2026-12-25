"""Network-level search for the a=0 gap: X produced only autocatalytically (c_X == 0 on ker N), rank 3,
X in a conservation law. Test: saddle, ray hypotheses (A(t)>0, Delta2(t)>0, t>0), r0<=0, X fires?
Also a>0 'definition-only' cases. python3 -I azero_search.py seed nnets"""
import sys, random, itertools, json
import sympy as sp, numpy as np
src=open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'net_test.py')).read()
pre=src.split("stats={")[0]
sys.argv=[sys.argv[0],sys.argv[1],sys.argv[2]]
exec(pre)            # helpers: R, complexes, pos_flux, red, fires, ray (seeded)
def gen():
    n=random.choice([4,5]); X=0
    others=list(range(1,n))
    rx=[]
    # autocatalytic production of X: X + Y -> 2X  (Y other), consumption X -> Y' or X + Y -> Y + Y'
    for _ in range(random.randint(1,2)):
        yv=random.choice(others); y=[0]*n; y[X]=1; y[yv]+=1; z=[0]*n; z[X]=2
        if random.random()<0.4:
            w=random.choice(others); z[w]+=1; y[w]+=1   # catalysed by w
            if sum(y)>3: continue
        rx.append((tuple(y),tuple(z)))
    for _ in range(random.randint(1,2)):
        y=[0]*n; y[X]=1; z=[0]*n; z[random.choice(others)]=1
        if random.random()<0.4:
            w=random.choice(others); y[w]+=1; z[w]+=1
        rx.append((tuple(y),tuple(z)))
    cx=[c for c in complexes(n,2) if c[X]==0 and sum(c)>=1]
    for _ in range(random.randint(2,5)):
        y=random.choice(cx); z=random.choice([c for c in cx if c!=y])
        rx.append((y,z))
        if random.random()<0.3: rx.append((z,y))
    N=sp.Matrix([[z[i]-y[i] for (y,z) in rx] for i in range(n)]); Y=sp.Matrix([[y[i] for (y,z) in rx] for i in range(n)])
    if N.rank()!=3: return None
    LK=N.T.nullspace()
    if not any(k[X]!=0 for k in LK): return None
    return n,n-3,rx,N,Y
out={'nets':0,'saddles':0,'a0_hyp':[0,0,0,0],'a0_fire_r0le0':[],'cX_identically_0':0}
done=0
while done<int(sys.argv[2]):
    g=gen()
    if g is None: continue
    n,c,rx,N,Y=g; X=0
    v=pos_flux(N)
    if v is None: continue
    done+=1; out['nets']+=1
    M=N*sp.diag(*v)*Y.T
    for s_ in range(8):
        h=[R(30,10) for _ in range(n)]
        if s_>=4:
            k=random.randrange(n); hs=sp.Symbol('hs'); hh=list(h); hh[k]=hs
            p=red(sp.expand((lam*sp.eye(n)-M*sp.diag(*hh)).det(method='berkowitz')),c)
            sol=sp.solve(sp.Eq(sp.expand(p[3]),-sp.Rational(1,10**random.randint(1,5))),hs)
            if not sol or not sol[0].is_positive: continue
            h[k]=sol[0]
        J=M*sp.diag(*h)
        if J[X,X]!=0: continue
        P=red(sp.expand((lam*sp.eye(n)-J).det(method='berkowitz')),c)[1:]
        if P[2]>=0: continue
        out['saddles']+=1
        JX=J.copy(); JX.row_del(X); JX.col_del(X)
        Rr=red(sp.expand((lam*sp.eye(n-1)-JX).det(method='berkowitz')),c-1)[1:]
        Apos,Dpos,defreg=ray(P,Rr); f=bool(fires(P,Rr))
        if Apos and Dpos:
            out['a0_hyp'][2*int(bool(Rr[2]>0))+int(f)]+=1; bb=P[1]-Rr[1]; out.setdefault('b<0',0); out['b<0']+=int(bool(bb<0)); out.setdefault('b+A2<0',0); out['b+A2<0']+=int(bool(bb+P[0]**2<0))
            if f and Rr[2]<=0: out['a0_fire_r0le0'].append(str((rx,v.T.tolist(),[str(x) for x in h],P,Rr)))
print(json.dumps({k:(v if k!='a0_fire_r0le0' else (len(v),v[:3])) for k,v in out.items()},indent=1))
