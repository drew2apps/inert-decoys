import os as _os
_HERE = _os.path.dirname(_os.path.abspath(__file__))
import sys; sys.path.insert(0,__file__.rpartition("/")[0] or ".")
import json, numpy as np, fast as Fm
D=_os.path.join(_HERE, '..', '..', 'studies', 'realistic-decoys') + '/'
F=json.load(open(D+'frontier.json'))
print(f"{'target':12s} {'key':34s} {'ERKtot':>9s} {'MEKtot':>9s} {'MKPtot':>9s} {'XZ nM':>9s} {'Zfree':>9s} {'kon':>9s} {'per min':>8s}")
rows=[]
for X in F:
  for key in F[X]:
    r=F[X][key]
    if not isinstance(r,dict): continue
    x=Fm.ss(*r['free']); J=Fm.jac(x)
    ph=Fm.phi(J,X,r['w']); ab=Fm.binder(ph,r['w'])
    assert ab is not None, (X,key)
    a,b=ab
    kon=r['kon_per_M_s']/1e9; koff=b-kon*x[Fm.IX[X]]
    T,z,XZ=Fm.decoy_totals(x,X,a,kon,koff)
    rows.append(dict(X=X,key=key,T=T,XZ=XZ,z=z,alpha_mine=a,beta_mine=b,alpha_theirs=r['alpha'],beta_theirs=r['beta'],koff_mine=koff,koff_theirs=r['koff']))
    print(f"{X:12s} {key:34s} {T['ERK']:9.0f} {T['MEK']:9.0f} {T['MKP']:9.0f} {XZ:9.0f} {z:9.0f} {r['kon_per_M_s']:9.3g} {r['period_min']:8.0f}")
print()
for r in rows[:3]: print(r['X'],r['key'],'alpha mine/theirs',r['alpha_mine'],r['alpha_theirs'],'beta',r['beta_mine'],r['beta_theirs'],'koff',r['koff_mine'],r['koff_theirs'])
json.dump(rows,open('eff_tot.json','w'),indent=1,default=float)
