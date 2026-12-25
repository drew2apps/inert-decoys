import sys; sys.path.insert(0,__file__.rpartition("/")[0] or ".")
import resource; resource.setrlimit(resource.RLIMIT_AS,(3_000_000_000,3_000_000_000))
import time, sympy as sp, exact_core as E, mymodel as MM
x=E.state([522.3345074266838, 20.309176209047347, 20.309176209047347])
for X in MM.SPECIES:
    t=time.time()
    try: f,wit=E.firing_decision(x,X)
    except Exception as e: f='ERR '+type(e).__name__
    print(f'{X:12s} fires={f}  {time.time()-t:.1f}s', flush=True)
