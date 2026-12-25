import sys; sys.path.insert(0,__file__.rpartition("/")[0] or ".")
import json, numpy as np, fast as Fm
from sim_mine import setup, run
X,key=sys.argv[1],'shortest_period_with_kon_ge_1e4'
print('Re(lambda) along s:')
for s in [0.98,0.99,0.995,0.999,1.0,1.001,1.005,1.01,1.02]:
    r,sp2,Nm,Ya,kv,xe=setup(X,key,s)
    ev=np.linalg.eigvals(Fm.jac(xe,Nm,Ya,kv)); ev=ev[np.abs(ev.imag)>1e-6]
    e=ev[np.argmax(ev.real)]
    print(f'   s={s:7.4f}  Re={e.real:+.4e}  Im={abs(e.imag):.6f}')
