import numpy as np, sympy as sp
rx=[((1,1,0,1),(2,1,0,0)),((1,0,1,0),(2,0,0,0)),((1,0,0,1),(0,1,0,1)),((1,0,0,0),(0,1,0,0)),((0,2,0,0),(0,0,2,0)),
    ((0,0,1,1),(0,0,0,2)),((0,0,1,1),(0,1,0,1)),((0,1,0,1),(0,0,1,1))]
N=sp.Matrix([[z[i]-y[i] for y,z in rx] for i in range(4)]); Y=np.array([[y[i] for y,z in rx] for i in range(4)],float)
K=np.array([[float(x) for x in k] for k in N.nullspace()]).T; Nf=np.array(N.tolist(),float)
print('flux cone basis dim',K.shape[1]); rng=np.random.default_rng(0)
# sample positive fluxes by rejection in kernel coordinates
from scipy.optimize import linprog
cnt=dict(tot=0,Aneg=0,D2neg=0,imag=0,stable=0)
for _ in range(200000):
    c=rng.normal(0,1,K.shape[1]); v=K@c
    if (v<=0).any(): continue
    h=np.exp(rng.uniform(-8,8,4)); J=Nf@np.diag(v)@Y.T@np.diag(h)
    co=np.poly(J); A,B,C=co[1],co[2],co[3]; cnt['tot']+=1
    cnt['Aneg']+=A<=0; cnt['D2neg']+=A*B-C<=0; cnt['stable']+=(A>0 and C>0 and A*B-C>0)
print(cnt)
