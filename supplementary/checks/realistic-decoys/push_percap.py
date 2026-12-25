import sys; sys.path.insert(0,__file__.rpartition("/")[0] or ".")
import json, numpy as np, fast as Fm
from scipy.optimize import minimize
rng=np.random.default_rng(3)
def design(p, X):
    M,E,F,w = np.exp(p)
    if not np.all(np.isfinite([M,E,F,w])): return None
    x=Fm.ss(M,E,F); 
    if not np.all(np.isfinite(x)) or x.min()<=0: return None
    J=Fm.jac(x); ph=Fm.phi(J,X,w); ab=Fm.binder(ph,w)
    if ab is None: return None
    a,b=ab; xX=x[Fm.IX[X]]
    kon=(b-1e-5)/xX           # largest kon with koff >= 1e-5
    if kon<=0: return None
    koff=b-kon*xX; z=a/kon; XZ=a*xX/koff; Zt=z+XZ
    per=2*np.pi/w
    T,_,_=Fm.decoy_totals(x,X,a,kon,koff)
    ev=np.linalg.eigvals(J); ev=ev[np.argsort(np.abs(ev))][3:]
    nu=int((ev.real>0).sum())
    return dict(M=M,E=E,F=F,w=w,kon_per_M_s=kon*1e9,koff=koff,Kd=koff/kon,Ztot=Zt,XZ=XZ,per_min=per/60,
                bound=XZ/(xX+XZ),xX=xX,tot_core=Fm.totals(x),tot_eff=T,nu=nu,alpha=a,beta=b)
def obj(p,X,needs_saddle,cap_Z,cap_per):
    d=design(p,X)
    if d is None: return 1e3
    pen=0.0
    if d['Ztot']>cap_Z: pen+= 10*np.log(d['Ztot']/cap_Z)
    if d['per_min']>cap_per: pen+= 10*np.log(d['per_min']/cap_per)
    if needs_saddle and d['nu']!=1: pen+= 5.0
    for k in ('ERK','MEK','MKP'):
        if d['tot_eff'][k]>1e4: pen+= 10*np.log(d['tot_eff'][k]/1e4)
    return -np.log10(d['kon_per_M_s'])+pen
out={}
import itertools
for X in ['MAPKK','Mpp']:
  for cap_per in (60.0,360.0,1440.0,4320.0):
    needs_saddle=True
    best=None
    for trial in range(250):
        p0=np.log([10**rng.uniform(-1,4),10**rng.uniform(-1,4),10**rng.uniform(-1,4),10**rng.uniform(-5,-1)])
        if obj(p0,X,needs_saddle,1e4,cap_per)>=1e3: continue
        r=minimize(obj,p0,args=(X,needs_saddle,1e4,cap_per),method='Nelder-Mead',options=dict(maxiter=600,xatol=1e-8,fatol=1e-10))
        d=design(r.x,X)
        if d is None: continue
        if d['Ztot']>1e4 or d['per_min']>cap_per or (needs_saddle and d['nu']!=1) or max(d['tot_eff'].values())>1e4: continue
        if best is None or d['kon_per_M_s']>best['kon_per_M_s']: best=d
    out[f'{X}|cap={cap_per}']=best
    print(f"{X:10s} cap_period={cap_per:6.0f} min  kon<= {best['kon_per_M_s']:.3g}/M/s  Kd {best['Kd']:.3g} nM  per {best['per_min']:.0f} min  Ztot {best['Ztot']:.0f}  bound {best['bound']:.4f}  core tot {({k:round(v) for k,v in best['tot_core'].items()})}  eff tot {({k:round(v) for k,v in best['tot_eff'].items()})}" if best else f"{X} cap={cap_per} none", flush=True)
json.dump(out,open('push_kon_percap.json','w'),indent=1,default=float)
