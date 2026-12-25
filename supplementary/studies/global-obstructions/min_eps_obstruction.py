"""How scarce can a steady state with lambda1+lambda2 >= 0 (2-contraction obstruction) be?  Minimise eps=E_T/S_T
over log-rates (irreversible binding unless irr=0), (Mp,E,F), subject to s2>=0, c=F_T/E_T in [cmin,cmax], rates in 10^[-R,R]."""
import sys; sys.path.insert(0, __file__.rsplit("/",1)[0])
import numpy as np, json
from scipy.optimize import minimize
from dfcmodel import *
irr=int(sys.argv[1]); cmax=float(sys.argv[2]); Rr=float(sys.argv[3]); seed=int(sys.argv[4])
free=[0,2,3,5,6,8,9,11] if irr else list(range(12))
def unpack(z):
    p=np.zeros(12); p[free]=10**z[:len(free)]; Mp,E,F=10**z[len(free):]; return p,Mp,E,F
def evals(z):
    p,Mp,E,F=unpack(z); x=steady(Mp,E,F,p); ev=np.linalg.eigvals(jr(x,p)); ev=ev[np.argsort(-ev.real)]
    T=L@x; return (ev[0]+ev[1]).real/np.abs(ev).max(), T[1]/T[0], T[2]/T[1]
def obj(z):
    if np.any(np.abs(z[:len(free)])>Rr) or np.any(np.abs(z[len(free):])>4): return 1e3
    s2,eps,c=evals(z); pen=0
    if s2<1e-3: pen+=100*(1e-3-s2)
    if c>cmax: pen+=10*np.log10(c/cmax)
    if c<1/cmax: pen+=10*np.log10((1/cmax)/c)
    return np.log10(eps)+pen
rng=np.random.default_rng(seed); best=(np.inf,None)
hits=json.load(open('obs_seed1_irr%d_span2.0.json'%irr))['hits']
starts=[np.concatenate([np.log10(np.array(h['p'])[free]),np.log10(h['MpEF'])]) for h in hits if h['s2']>0]
for z in starts:
    s2,eps,c=evals(z)
    if s2>0:
        r=minimize(obj,z,method='Nelder-Mead',options=dict(maxiter=20000,xatol=1e-6,fatol=1e-8))
        s2,eps,c=evals(r.x)
        if s2>0 and 1/cmax<=c*1.0001 and c<=cmax*1.0001 and eps<best[0]: best=(eps,r.x.tolist(),s2,c); print('eps=%.3g s2/|ev|=%.3g c=%.3g'%(eps,s2,c),flush=True)
json.dump(dict(best=best),open(f'mineps_irr{irr}_c{cmax}_R{Rr}_s{seed}.json','w'))
