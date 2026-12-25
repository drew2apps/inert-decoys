"""Search for counterexamples to D' with power-of-2 data (small rationals), then verify exactly with study `decoy-criterion`'s verify."""
import sys, json, numpy as np, clib
from fractions import Fraction as Fr
sys.path.insert(0, '../decoy-criterion'); import qlib, q_run
from c_exact import core
net, X, NS, seed, span = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
S = clib.setup(net); a = clib.reduce(clib.coeffs(S)); m = len(a) - 1
nv = S['ctx'].nvars(); i = S['sp'].index(X); n = S['n']; nc = len(S['C'])
Rk, Dk = [], []
for x in a[1:]:
    Ec = np.array(x.monoms(), float).reshape(-1, nv); Cc = np.array([int(c) for c in x.coeffs()], float)
    has = Ec[:, i] > 0; Rk.append((Ec[~has], Cc[~has])); Dk.append((Ec[has], Cc[has]))
W = np.exp(np.linspace(-10, 10, 2500)); lam = 1j * W
rng = np.random.default_rng(seed)
out = []
for chunk in range(NS // 400):
    E2 = rng.integers(-span, span + 1, size=(400, nv)); E2[:, i] = 0; E2[:, -1] = 0
    L = 2.0 ** E2; lg = np.log(L)
    ev = lambda E, C: (np.exp(lg @ E.T) * C).sum(1) if len(C) else np.zeros(400)
    b = np.array([ev(*r) for r in Rk]).T; d = np.array([ev(*r) for r in Dk]).T
    Rw = np.ones((400, len(W)), complex) * lam ** m; Dw = np.zeros((400, len(W)), complex)
    for k in range(1, m + 1):
        Rw += b[:, k - 1:k] * lam ** (m - k); Dw += d[:, k - 1:k] * lam ** (m - k)
    z = Dw / Rw; q2 = (z.real < 0) & (z.imag > 0); z0 = d[:, -1] / b[:, -1]
    for s in np.nonzero(q2.any(1))[0]:
        if b[s, -1] <= 0: continue
        j = np.argmin(np.where(q2[s], z[s].real, np.inf))
        tH = -1 / z[s, j].real; tf = -1 / z0[s] if d[s, -1] < 0 else np.inf
        if tH < tf * (1 - 1e-6):
            # choose h_X = power of 2 strictly inside (tH, tf)
            ks = [k for k in range(-12, 13) if tH * 1.0001 < 2.0 ** k < tf * 0.9999]
            if not ks: continue
            out.append((E2[s].tolist(), ks, tH, tf, float(W[j])))
print(len(out), 'float candidates')
good = []
for E2, ks, tH, tf, wf in out:
    for k in ks:
        h = [Fr(2) ** e for e in E2[:n]]; h[i] = Fr(2) ** k
        c = [Fr(2) ** e for e in E2[n:n + nc]]
        x = [1 / hh for hh in h]
        J, p, r, pr, rr = core(net, X, x, c)
        Hm = qlib.hurwitz_minors(pr)
        if not (all(e > 0 for e in Hm) and all(e > 0 for e in pr)): continue
        best = None
        for w in np.geomspace(1e-4, 1e3, 3000):
            re, im = qlib.phi([float(e) for e in p], [float(e) for e in r], w)
            mg = min(-re, im) / abs(complex(re, im))
            if best is None or mg > best[0]: best = (mg, w)
        if best[0] <= 0: continue
        for den in (4, 16, 64, 256, 1024, 4096):
            wq = Fr(best[1]).limit_denominator(den)
            if wq <= 0: continue
            wi = q_run.verify(net, X, x, c, wq)
            if wi and wi['ok']:
                good.append(dict(E=E2, hXexp=k, core_a6=str(pr[0]), core_hurwitz=[str(e) for e in Hm], witness=wi, margin=best[0]))
                print('EXACT stable-core witness', X, 'x exps', [-e for e in E2[:n]], 'hX=2^%d' % k, 'c exps', E2[n:n + nc], 'omega', wi['omega'], 'margin %.3g' % best[0], 'Zbound %.4f' % wi['Z_bound_fraction'], flush=True)
                break
        if len(good) >= 3: break
    if len(good) >= 3: break
json.dump(good, open(f'cex_nice_{net}_{X}.json', 'w'), indent=1)
