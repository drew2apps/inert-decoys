"""Adversarial search for a stable-core decoy Hopf with X = M (or any X): local optimisation (Nelder-Mead in log
coordinates) of f = min_{w: zeta(iw) in Q2} (Re zeta(iw) - zeta0)/|zeta0| (negative = counterexample), from Q2 starts."""
import sys, json, time, numpy as np, clib
from scipy.optimize import minimize
net, X, NS, seed, LR = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5])
S = clib.setup(net); a = clib.reduce(clib.coeffs(S)); m = len(a) - 1; nv = S['ctx'].nvars(); i = S['sp'].index(X)
Rk, Dk = [], []
for x in a[1:]:
    Ec = np.array(x.monoms(), float).reshape(-1, nv); Cc = np.array([int(c) for c in x.coeffs()], float)
    has = Ec[:, i] > 0; Rk.append((Ec[~has], Cc[~has])); Dk.append((Ec[has], Cc[has]))
free = [k for k in range(nv) if k != i and k != nv - 1]
W = np.exp(np.linspace(-14, 14, 1500)); lam = 1j * W
MODE = sys.argv[6] if len(sys.argv) > 6 else 'stable'
def obj(y):
    lg = np.zeros(nv); lg[free] = np.clip(y, -12, 12)
    b = np.array([(np.exp(E @ lg) * C).sum() if len(C) else 0. for E, C in Rk])
    d = np.array([(np.exp(E @ lg) * C).sum() if len(C) else 0. for E, C in Dk])
    if MODE == 'stable' and b[-1] <= 0: return 1.0
    Rw = lam ** m + sum(b[k - 1] * lam ** (m - k) for k in range(1, m + 1))
    Dw = sum(d[k - 1] * lam ** (m - k) for k in range(1, m + 1))
    z = Dw / Rw; q2 = (z.real < 0) & (z.imag > 0)
    if MODE == 'any': return -(np.minimum(-z.real, z.imag) / np.abs(z)).max()
    if MODE == 'bneg': return (-(np.minimum(-z.real, z.imag) / np.abs(z)).max()) if b[-1] < 0 else 1.0
    if not q2.any(): return 1.0
    z0 = d[-1] / b[-1]
    if z0 >= 0: return -1.0 - (np.minimum(-z.real, z.imag)[q2]).max() / np.abs(z).max()   # no fold: any Q2 = counterexample
    return (z.real[q2].min() - z0) / abs(z0)
rng = np.random.default_rng(seed); best = (1, None); t0 = time.time(); starts = 0
while starts < NS:
    y0 = rng.uniform(-LR, LR, len(free))
    f0 = obj(y0)
    if f0 >= 1 or (MODE != 'stable' and f0 >= 0.999): continue
    starts += 1
    r = minimize(obj, y0, method='Nelder-Mead', options=dict(maxfev=1500, xatol=1e-4, fatol=1e-9))
    if r.fun < best[0]:
        best = (r.fun, r.x.tolist()); print('start', starts, 'f0 %.3g -> %.3g' % (f0, r.fun), round(time.time() - t0), flush=True)
json.dump(dict(net=net, X=X, best=best), open(f'adv_{net}_{X}_{seed}.json', 'w'))
print('BEST', best[0])
