import sys; sys.path.insert(0,__file__.rpartition("/")[0] or ".")
import time, sympy as sp, exact_core as E, mymodel as MM
x=E.state([160.37187437513293]*2+[88.86238162743398])
print('RHP',E.core_spectrum_count(x))
for X in MM.SPECIES:
    t=time.time(); f,wit=E.firing_decision(x,X); print(f'{X:12s} fires={f}  {time.time()-t:.1f}s', flush=True)
