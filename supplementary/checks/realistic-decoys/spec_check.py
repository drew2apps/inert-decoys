import os as _os
_HERE = _os.path.dirname(_os.path.abspath(__file__))
import sys; sys.path.insert(0,__file__.rpartition("/")[0] or ".")
import json, numpy as np, fast as Fm
D=_os.path.join(_HERE, '..', '..', 'studies', 'realistic-decoys') + '/'
F=json.load(open(D+'frontier.json'))
for X,key in [('Mp_MAPKK','shortest_period_with_kon_ge_1e4'),('MAPKK','shortest_period_with_kon_ge_1e4')]:
    r=F[X][key]; kon=r['kon_per_M_s']/1e9; koff=r['koff']
    x=Fm.ss(*r['free']); xX=x[Fm.IX[X]]; z=r['alpha']/kon; XZ=kon*xX*z/koff
    sp2,Nm,Ya,kv=Fm.ext(X,kon,koff); xe=np.concatenate([x,[z,XZ]])
    print(X,key,'residual',np.abs(Fm.rhs(xe,Nm,Ya,kv)).max())
    J=Fm.jac(xe,Nm,Ya,kv); ev=np.linalg.eigvals(J)
    ev=ev[np.argsort(-ev.real)]
    print('  eigenvalues (sorted by Re):')
    for e in ev: print(f'    {e.real:+.6e} {e.imag:+.6e}i')
    print('  target w', r['w'])
