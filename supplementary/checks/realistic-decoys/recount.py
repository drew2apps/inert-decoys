import os as _os
_HERE = _os.path.dirname(_os.path.abspath(__file__))
import sys; sys.path.insert(0,__file__.rpartition("/")[0] or ".")
import json, numpy as np, fast as Fm
g=np.logspace(-1,4,40); n=0; tots=[]
for M in g:
  for E in g:
    for Fr in g:
        x=Fm.ss(M,E,Fr); T=Fm.totals(x)
        if not all(10<=T[k]<=5000 for k in T): continue
        ev=np.linalg.eigvals(Fm.jac(x)); ev=ev[np.argsort(np.abs(ev))][3:]
        nu=int((ev.real>0).sum())
        if nu>=1: n+=1; tots.append([T['ERK'],T['MEK'],T['MKP'],nu])
t=np.array(tots)
print('my count of unstable states on the same 40^3 grid:',n,' (report: 1178)')
print('  nu==1:',int((t[:,3]==1).sum()),' nu>=2:',int((t[:,3]>=2).sum()))
print('  ERK',t[:,0].min(),t[:,0].max(),'MEK',t[:,1].min(),t[:,1].max(),'MKP',t[:,2].min(),t[:,2].max())
# residence times and bound fractions at the design points
D=_os.path.join(_HERE, '..', '..', 'studies', 'realistic-decoys') + '/'
F=json.load(open(D+'frontier.json'))
print()
print(f"{'target':12s} {'key':34s} {'1/koff (h)':>11s} {'period (h)':>10s} {'ratio':>7s} {'kappa=a/b':>10s} {'bound%':>8s} {'Kd nM':>8s}")
for X in F:
  for key in F[X]:
    r=F[X][key]
    if not isinstance(r,dict): continue
    kon=r['kon_per_M_s']/1e9; koff=r['koff']; a=r['alpha']; b=r['beta']
    bf=a/(a+koff)
    print(f"{X:12s} {key:34s} {1/koff/3600:11.2f} {r['period_min']/60:10.2f} {1/koff/(r['period_min']*60):7.1f} {a/b:10.1f} {100*bf:8.3f} {r['Kd_nM']:8.3g}")
