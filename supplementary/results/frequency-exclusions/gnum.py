"""Numeric (computed): sign of G = a5^2 + h_X (a4 d6 - a5 d5) at fold states h_X = t_f, by fold type; also a5, a4."""
import sys, numpy as np, plib
net, X, LR, NS, seed = sys.argv[1], sys.argv[2], float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
Nm = plib.Num(net, X); m = Nm.m; nv = Nm.nv; i = Nm.i; rng = np.random.default_rng(seed)
out = {'B': [], 'C': []}
for ch in range(0, NS, 2000):
    lg = rng.uniform(-LR, LR, size=(2000, nv)); lg[:, i] = 0; lg[:, -1] = 0
    b, d = Nm.coeffs(lg); b6, d6 = b[:, m], d[:, m]
    ok = b6 * d6 < 0; t = -b6[ok] / d6[ok]; bb, dd = b[ok], d[ok]
    a = bb + t[:, None] * dd
    G = a[:, m - 1] ** 2 + t * (a[:, m - 2] * dd[:, m] - a[:, m - 1] * dd[:, m - 1])
    Gn = G / (a[:, m - 1] ** 2 + t * (np.abs(a[:, m - 2] * dd[:, m]) + np.abs(a[:, m - 1] * dd[:, m - 1])))
    ty = np.where(bb[:, m] > 0, 'B', 'C')
    for T in 'BC': out[T].append(Gn[ty == T])
for T in 'BC':
    g = np.concatenate(out[T]); print(net, X, T, 'n', len(g), 'min normalised G', g.min() if len(g) else None, 'frac G<0', (g < 0).mean() if len(g) else None)
