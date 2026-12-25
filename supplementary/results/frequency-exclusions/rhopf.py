"""Necessary condition probe (computed): can the clamped polynomial R (and the limit polynomial D) have a complex
root pair in the open right half-plane? If R crosses the imaginary axis transversally somewhere, zeta = D/R sweeps a
half-plane on one side and enters Q2 there (|zeta| large) -> firing. usage: NET X LR NS seed"""
import sys, numpy as np, plib
net, X, LR, NS, seed = sys.argv[1], sys.argv[2], float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
Nm = plib.Num(net, X); m = Nm.m; nv = Nm.nv; i = Nm.i; rng = np.random.default_rng(seed)
best = {'R': -9, 'D': -9}; ex = {}
cnt = {'R': 0, 'D': 0}
for ch in range(0, NS, 2000):
    lg = rng.uniform(-LR, LR, size=(2000, nv)); lg[:, i] = 0; lg[:, -1] = 0
    b, d = Nm.coeffs(lg)
    for s in range(2000):
        for nm, co in (('R', b[s]), ('D', d[s, 1:])):
            r = np.roots(co / co[0]); sc = abs(co[1] / co[0])
            cx = r[np.abs(r.imag) > 1e-9 * sc]
            if len(cx):
                v = cx.real.max() / sc
                if v > 0: cnt[nm] += 1
                if v > best[nm]: best[nm] = v; ex[nm] = lg[s].tolist()
print(net, X, 'LR', LR, 'states', NS, 'complex RHP pairs:', cnt, 'max Re/scale', best)
