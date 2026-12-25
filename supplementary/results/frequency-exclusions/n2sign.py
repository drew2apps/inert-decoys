"""Numeric: sign of -N2*d6 by (sgn b6, sgn d6) class (G = N2/(-d6) at the fold)."""
import sys, numpy as np, plib
net, X, LR, NS = sys.argv[1], sys.argv[2], float(sys.argv[3]), int(sys.argv[4])
Nm = plib.Num(net, X); m = Nm.m; nv = Nm.nv; i = Nm.i; rng = np.random.default_rng(5)
lg = rng.uniform(-LR, LR, size=(NS, nv)); lg[:, i] = 0; lg[:, -1] = 0
b, d = Nm.coeffs(lg)
b4, b5, b6, d4, d5, d6 = b[:, m-2], b[:, m-1], b[:, m], d[:, m-2], d[:, m-1], d[:, m]
N2 = b6*b4*d6 - b6**2*d4 + b6*b5*d5 - d6*b5**2
sc = np.abs(b6*b4*d6) + b6**2*np.abs(d4) + np.abs(b6*b5*d5) + np.abs(d6)*b5**2
v = -N2*d6/(sc*np.abs(d6))
for s6 in (1, -1):
    for t6 in (1, -1):
        k = (np.sign(b6) == s6) & (np.sign(d6) == t6)
        if k.sum(): print(net, X, 'sgn b6', s6, 'sgn d6', t6, 'n', k.sum(), 'min normalised -N2 d6', v[k].min(), 'frac<0', (v[k] < 0).mean())
