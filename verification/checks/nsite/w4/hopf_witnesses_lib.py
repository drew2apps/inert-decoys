"""helpers: rate constants from (x, phi); double-zero binder parameters (alpha0, beta0)."""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'checks'))
from nsite_closed_form import species
from nsite_tools import reactions, reduced
def rates(n, x, phi):
    k = []
    for a, b, kk in reactions(n):
        v = phi[kk]
        for s, c in a.items(): v /= x[s]**c
        k.append(v)
    return k

def dz(n, x, phi, X):
    sp = species(n); ix = {s: i for i, s in enumerate(sp)}; h = [1/x[s] for s in sp]
    p = reduced(n, phi, h); r = reduced(n, phi, h, clamp=ix[X])
    W = p[1]*r[0] - p[0]*r[1]; assert p[0] < 0 < r[0] and W > 0
    return p[0]**2/W, -p[0]*r[0]/W

