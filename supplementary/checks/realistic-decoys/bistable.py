import os as _os
_HERE = _os.path.dirname(_os.path.abspath(__file__))
import sys; sys.path.insert(0,__file__.rpartition("/")[0] or ".")
import json, numpy as np, fast as Fm
from scipy.optimize import fsolve
D=_os.path.join(_HERE, '..', '..', 'studies', 'realistic-decoys') + '/'
F=json.load(open(D+'frontier.json')); S=json.load(open(D+'saddles.json'))
def states_at(T):
    def g(p):
        M,E,Fr=np.exp(p); x=Fm.ss(M,E,Fr); t=Fm.totals(x)
        return [np.log(t['ERK']/T[0]), np.log(t['MEK']/T[1]), np.log(t['MKP']/T[2])]
    roots=[]
    rng=np.random.default_rng(0)
    for _ in range(400):
        p0=np.log([10**rng.uniform(-2,4.2),10**rng.uniform(-2,4.2),10**rng.uniform(-2,4.2)])
        try: p,info,ier,msg=fsolve(g,p0,full_output=True)
        except Exception: continue
        if ier!=1 or max(abs(np.array(g(p))))>1e-9: continue
        v=np.exp(p)
        if any(np.allclose(np.log(v),np.log(r),rtol=0,atol=1e-6) for r in roots): continue
        roots.append(v)
    out=[]
    for v in roots:
        x=Fm.ss(*v); ev=np.linalg.eigvals(Fm.jac(x)); ev=ev[np.argsort(np.abs(ev))][3:]
        out.append((v, int((ev.real>1e-12).sum()), float(x[Fm.IX['Mpp']])))
    return sorted(out,key=lambda r:r[2])
cases=[('design Mp_MAPKK', F['Mp_MAPKK']['shortest_period_with_kon_ge_1e4']['tot_nM']),
       ('design MAPKK', F['MAPKK']['shortest_period_with_kon_ge_1e4']['tot_nM']),
       ('Markevich defaults 500/50/100',[500.,50.,100.]),
       ('saddle308', S[308]['tot']), ('saddle118', S[118]['tot'])]
for nm,T in cases:
    r=states_at(T)
    print(f"{nm:32s} totals {[round(t) for t in T]}: {len(r)} steady states -> " +
          ', '.join(f"Mpp={m:.4g} nM (unstable dims {nu})" for _,nu,m in r), flush=True)
