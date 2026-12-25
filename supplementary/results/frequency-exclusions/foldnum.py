"""Numeric (computed): does a fold state fire? For random other variables, put h_X = t_f = -b6/d6 (if > 0),
then test Pt/R in open Q1 over a frequency grid; report max raw margin min(Re, Im)/|.| per fold type."""
import sys, numpy as np, plib
net, X, LR, NS, seed = sys.argv[1], sys.argv[2], float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
Nm = plib.Num(net, X); m = Nm.m; nv = Nm.nv; i = Nm.i
rng = np.random.default_rng(seed); W = np.logspace(-8, 5, 1300)
best = {'B': -9, 'C': -9}; cnt = {'B': 0, 'C': 0}; hits = {'B': 0, 'C': 0}
for ch in range(0, NS, 500):
    lg = rng.uniform(-LR, LR, size=(500, nv)); lg[:, i] = 0; lg[:, -1] = 0
    b, d = Nm.coeffs(lg)
    for s in range(500):
        b6, d6 = b[s, m], d[s, m]
        if b6 * d6 >= 0: continue
        t = -b6 / d6; ty = 'B' if b6 > 0 else 'C'; cnt[ty] += 1
        a = b[s] + t * d[s]               # a6 ~ 0
        sc = abs(a[1]); w = W * sc; l = 1j * w
        z = np.polyval(a[:m], l) / np.polyval(b[s], l)
        g = np.minimum(z.real, z.imag) / np.abs(z)
        best[ty] = max(best[ty], float(g.max())); hits[ty] += int(np.any((z.real > 0) & (z.imag > 0)))
print(net, X, 'LR', LR, 'folds', cnt, 'max margin', {k: round(v, 5) for k, v in best.items()}, 'grid hits', hits)
