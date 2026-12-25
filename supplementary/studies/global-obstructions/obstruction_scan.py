"""Necessary conditions at positive steady states of the DFC (no decoy).
(i) Li-Muldowney / 2-contraction (any norm, constant or state-dependent, any smooth coordinates) on a set containing
    a steady state x* needs J^[2](x*) Hurwitz, i.e. Re(l1+l2) < 0 for the two leading class eigenvalues.
(ii) K-monotonicity (any proper cone, any C^1 coordinates) near x* needs a REAL leading eigenvalue (Perron-Frobenius
    for cross-positive matrices); a non-real leading pair kills it.
Steady states are sampled through the exact parametrisation by free (Mp,E,F)."""
import sys, json, numpy as np
sys.path.insert(0, __file__.rsplit('/',1)[0])
from dfcmodel import *
seed=int(sys.argv[1]); nsamp=int(sys.argv[2]); irr=int(sys.argv[3]); span=float(sys.argv[4])
rng=np.random.default_rng(seed)
out=[]; cnt=dict(n=0,saddle=0,obs2=0,cplxlead=0,obs2_saddle=0)
for it in range(nsamp):
    p=10**rng.uniform(-span,span,12)
    if irr: p[[1,4,7,10]]=0.0
    Mp,E,F=10**rng.uniform(-span,span,3)
    x=steady(Mp,E,F,p)
    J=jr(x,p); ev=np.linalg.eigvals(J); ev=ev[np.argsort(-ev.real)]
    s2=(ev[0]+ev[1]).real; npos=int((ev.real>1e-12*np.abs(ev).max()).sum())
    lead_cplx=bool(abs(ev[0].imag)>1e-9*abs(ev[0]))
    T=L@x; eps=T[1]/T[0]; fr=T[2]/T[0]
    cnt["n"]+=1; cnt["saddle"]+=int(npos>0); cnt["obs2"]+=int(s2>=0); cnt["cplxlead"]+=int(lead_cplx); cnt["obs2_saddle"]+=int(s2>=0 and npos>0)
    if s2>=0 or lead_cplx:
        out.append(dict(p=p.tolist(),MpEF=[Mp,E,F],ev=[[z.real,z.imag] for z in ev],s2=s2,npos=npos,
                        lead_cplx=bool(lead_cplx),eps=eps,FT_over_ST=fr))
print(json.dumps(cnt))
json.dump(dict(counts=cnt,hits=out),open(f'obs_seed{seed}_irr{irr}_span{span}.json','w'))
