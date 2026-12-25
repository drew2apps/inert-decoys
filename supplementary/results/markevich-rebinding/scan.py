import numpy as np, sys, json; from mklib import *
def scan(k,n=48,lo=-2,hi=5,chunk=20000):
    g=np.logspace(lo,hi,n); M,E,F=[a.ravel() for a in np.meshgrid(g,g,g,indexing='ij')]
    out=dict(stable=0,focus2=0,saddle=0,other=0); pts=[]
    for s in range(0,M.size,chunk):
        x=steady(M[s:s+chunk],E[s:s+chunk],F[s:s+chunk],k)
        ev=np.linalg.eigvals(classA(x,k))
        sc=np.maximum(1e-12,np.abs(ev).max(-1,keepdims=True))
        rhp=(ev.real>1e-9*sc); nr=rhp.sum(-1); ncx=(rhp&(np.abs(ev.imag)>1e-9*sc)).sum(-1)
        out['stable']+=int((nr==0).sum()); f=(nr==2)&(ncx==2); out['focus2']+=int(f.sum())
        out['saddle']+=int((nr%2==1).sum()); out['other']+=int(((nr>0)&(nr%2==0)&~f).sum())
        for i in np.where(f)[0][:50]: pts.append([float(M[s+i]),float(E[s+i]),float(F[s+i])]+totals(x[i]).tolist())
    return out,pts
if __name__=='__main__':
    for name,fac in [('pub',1.0),('k15=0',0.0)]:
        k=KPUB.copy(); k[15]*=fac; o,p=scan(k); print(name,o,p[:3])
