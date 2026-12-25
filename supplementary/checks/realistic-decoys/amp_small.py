import sys; sys.path.insert(0,__file__.rpartition("/")[0] or ".")
import numpy as np
from sim_mine import setup, run
X,key='Mp_MAPKK','shortest_period_with_kon_ge_1e4'
for d,pert in [(1e-4,1e-5),(4e-4,1e-5),(1.6e-3,1e-5),(2.5e-3,1e-5),(2.5e-3,2e-2)]:
    r,sp2,Nm,Ya,kv,xe=setup(X,key,1-d); per=2*np.pi/r['w']; ipp=sp2.index('Mpp')
    y0=xe*(1+pert*np.cos(np.arange(len(xe))))
    _,amp,P,mean=run(Nm,Ya,kv,y0,800*per,per,ipp)
    print(f'  d={d:.1e} pert={pert:.0e}: amp={amp:.4g} nM period={None if P is None else round(P,2)} min mean={mean:.4g}', flush=True)
