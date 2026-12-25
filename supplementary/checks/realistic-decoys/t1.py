import sys; sys.path.insert(0,__file__.rpartition("/")[0] or ".")
import time, sympy as sp, exact_core as E, mymodel as MM
free=[160.37187437513293, 160.37187437513293, 88.86238162743398]
t=time.time(); x=E.state(free); print('ss', time.time()-t)
print('totals', {k: float(v) for k,v in MM.totals(x).items()})
t=time.time(); print('RHP count', E.core_spectrum_count(x), time.time()-t)
for X in ['Mp_MAPKK','M_MAPKK','M','Mpp_MKP3']:
    t=time.time(); print(X, E.firing_decision(x,X), '%.1fs'%(time.time()-t))
