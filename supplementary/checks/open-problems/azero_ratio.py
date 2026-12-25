"""Float probe: in a=0 networks (X produced only autocatalytically), can b + A^2 < 0 (needed for an a=0 firing
with r0<=0)?  b = -sum_k J_Xk J_kX, A = -tr J. Also check full float firing conditions when it happens."""
import sys, random, numpy as np, sympy as sp
src=open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'azero_search.py')).read().split("out={")[0]
src=src.replace("src=open(__file__.replace('azero_search.py','net_test.py')).read()","src=open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'net_test.py')).read()")
sys.argv=[sys.argv[0],sys.argv[1],'0']; exec(src)
rng=np.random.default_rng(int(sys.argv[1])); best=[]; nets=0; neg=0
import time; T=time.time()
while time.time()-T<420:
    g=gen()
    if g is None: continue
    n,c,rx,N,Y=g
    K=N.nullspace()
    if not K: continue
    Kf=np.array([[float(x) for x in k] for k in K]).T; Nf=np.array(N.tolist(),float); Yf=np.array(Y.tolist(),float)
    v0=pos_flux(N)
    if v0 is None: continue
    nets+=1; v0=np.array([float(x) for x in v0])
    for _ in range(300):
        cc=np.linalg.lstsq(Kf,v0,rcond=None)[0]*np.exp(rng.normal(0,0.3,len(K)))
        v=Kf@cc
        if (v<=0).any(): v=v0
        h=np.exp(rng.uniform(-6,6,n)); J=Nf@np.diag(v)@Yf.T@np.diag(h)
        A=-np.trace(J); b=-sum(J[0,k]*J[k,0] for k in range(1,n))
        sc=(b+A*A)/(abs(b)+A*A+1e-300)
        if sc<0: neg+=1; best.append((sc,rx))
print('nets',nets,'draws with b+A^2<0:',neg)
for x in sorted(best,key=lambda z:z[0])[:3]: print(x)
