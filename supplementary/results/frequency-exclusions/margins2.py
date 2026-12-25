"""Fold-state test Psi = At/R in open Q1, evaluated at ALL sampled states, grouped by (sign b6, sign d6). computed."""
import sys, numpy as np, plib
net, X, LR, NS, seed = sys.argv[1], sys.argv[2], float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
Nm = plib.Num(net, X); m = Nm.m; nv = Nm.nv; i = Nm.i
rng = np.random.default_rng(seed); W = np.logspace(-9, 5, 1400)
best = {}; cnt = {}
for ch in range(0, NS, 500):
    lg = rng.uniform(-LR, LR, size=(500, nv)); lg[:, i] = 0; lg[:, -1] = 0
    b, d = Nm.coeffs(lg)
    for s in range(500):
        key = (int(np.sign(b[s, m])), int(np.sign(d[s, m])))
        cnt[key] = cnt.get(key, 0) + 1
        sc = abs(b[s, 1]); w = W * sc; l = 1j * w
        A = np.array([b[s, m] * d[s, k] - b[s, k] * d[s, m] for k in range(m)])
        z = np.polyval(A, l) / np.polyval(b[s], l)
        raw = np.minimum(z.real, z.imag) / np.abs(z)
        # sign-only test on normalised F1, F2
        hit = np.any((z.real > 0) & (z.imag > 0))
        g = float(raw.max())
        if g > best.get(key, (-9,))[0]: best[key] = (g, bool(hit))
print(net, X, 'LR', LR, cnt)
for k in sorted(best): print('  (sgn b6, sgn d6) =', k, ' max raw margin', round(best[k][0], 6), ' any Q1 hit', best[k][1])
