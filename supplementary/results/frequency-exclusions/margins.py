"""Numeric margins (computed) for the two forbidden events, per line type.
usage: python3 margins.py NET X LOGRANGE NSTATES SEED
Prints, for each line type, the max over states of the normalised margin
 A/C lines: max_w min(Im zeta_n, -Re zeta_n)/|zeta_n| (zeta_n = Re zeta + i Im zeta * s/w)
 B lines: max_w min(Re Psi_n, Im Psi_n)/|Psi_n| (Psi_n = Re Psi + i Im Psi * s/w)
(> 0 would be a firing at a stable state; s = b1 is a frequency scale)."""
import sys, json, numpy as np
import plib
net, X, LR, NS, seed = sys.argv[1], sys.argv[2], float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
Nm = plib.Num(net, X); m = Nm.m; nv = Nm.nv; i = Nm.i
rng = np.random.default_rng(seed)
W = np.logspace(-9, 5, 1400)
res = {'A': [-9, None], 'C': [-9, None], 'B': [-9, None]}
cnt = {'A': 0, 'B': 0, 'C': 0, 'none': 0}
CH = 500
for ch in range(0, NS, CH):
    lg = rng.uniform(-LR, LR, size=(CH, nv)); lg[:, i] = 0; lg[:, -1] = 0
    b, d = Nm.coeffs(lg)
    b6, d6 = b[:, m], d[:, m]
    for s in range(CH):
        if b6[s] > 0 and d6[s] < 0: t = 'B'
        elif d6[s] > 0 and b6[s] < 0: t = 'C'
        elif d6[s] > 0 or (d6[s] == 0 and b6[s] > 0): t = 'A'
        else: cnt['none'] += 1; continue
        cnt[t] += 1
        sc = abs(b[s, 1]) + 1e-300
        w = W * sc; l = 1j * w
        R = np.polyval(b[s], l)
        if t == 'B':
            A = np.array([b6[s] * d[s, k] - b[s, k] * d6[s] for k in range(m)])
            z = np.polyval(A, l) / R
            zn = z.real + 1j * z.imag * sc / w
            g = np.minimum(zn.real, zn.imag) / np.abs(zn)
        else:
            dd = d[s].copy(); dd[0] = 0
            z = np.polyval(dd, l) / R
            zn = z.real + 1j * z.imag * sc / w
            g = np.minimum(zn.imag, -zn.real) / np.abs(zn)
        k = int(np.nanargmax(g))
        if g[k] > res[t][0]:
            res[t] = [float(g[k]), dict(lg=lg[s].round(3).tolist(), w_over_s=float(W[k]))]
print(net, X, 'LR', LR, 'counts', cnt)
for t in 'ABC':
    print('  type', t, 'max margin', res[t][0], ' w/s', None if res[t][1] is None else res[t][1]['w_over_s'])
json.dump(res, open(f'margins_{net}_{X}_{int(LR)}_{seed}.json', 'w'))
