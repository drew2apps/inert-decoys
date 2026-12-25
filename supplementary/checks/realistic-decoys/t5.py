import sys; sys.path.insert(0,__file__.rpartition("/")[0] or ".")
import time, resource, sympy as sp, exact_core as E, mymodel as MM
resource.setrlimit(resource.RLIMIT_AS,(3_000_000_000,3_000_000_000))
x=E.state([1701.2542798525858, 8.376776400682916, 8.376776400682916])
print('RHP',E.core_spectrum_count(x), flush=True)
for X in MM.SPECIES:
    t=time.time(); f,wit=E.firing_decision(x,X); print(f'{X:12s} fires={f}  {time.time()-t:.1f}s', flush=True)
