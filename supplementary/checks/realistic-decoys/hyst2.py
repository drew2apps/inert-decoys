import sys; sys.path.insert(0,__file__.rpartition("/")[0] or ".")
import json, numpy as np, fast as Fm
from sim_mine import setup, run
X,key='MAPKK','shortest_period_with_kon_ge_1e4'
r,sp2,Nm,Ya,kv,xe=setup(X,key,0.99); per=2*np.pi/r['w']; ipp=sp2.index('Mpp'); iZ=sp2.index('Z')
z0=r['alpha']/(r['kon_per_M_s']/1e9)
y,amp,P,mean=run(Nm,Ya,kv,xe*(1+1e-4*np.cos(np.arange(len(xe)))),400*per,per,ipp)
print(f'  s=0.99 established cycle: amp={amp:.4g} nM period={None if P is None else round(P,2)} min',flush=True)
cur=0.99
for s in (1.0,1.005,1.01,1.02,1.05):
    y=y.copy(); y[iZ]+= (s-cur)*z0; cur=s
    y,amp,P,mean=run(Nm,Ya,kv,y,400*per,per,ipp)
    print(f'  continued to s={s}: amp={amp:.4g} nM period={None if P is None else round(P,2)} min mean={mean:.4g}',flush=True)
