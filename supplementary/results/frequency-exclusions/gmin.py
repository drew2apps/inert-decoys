"""Find where G (fold low-frequency quantity) is relatively smallest: minimise G / (sum of |terms| of G) over fold
states (a6 = 0 solved for h_X), in log coordinates. computed diagnostics only."""
import sys, numpy as np, plib
from scipy.optimize import minimize
net, X = sys.argv[1], sys.argv[2]
import os; ONLYB = os.environ.get("ONLYB") == "1"
S, a, b, d, m, i = plib.bd(net, X); hX = S['H'][i]
G = a[m - 1] ** 2 + hX * (a[m - 2] * d[m] - a[m - 1] * d[m - 1]); a6 = a[m]
nv = S['ctx'].nvars(); names = S['hn'] + S['cn'] + ['u']
EG = np.array(G.monoms(), float); CG = np.array([int(c) for c in G.coeffs()], float)
Nm = plib.Num(net, X)
free = [k for k in range(nv - 1) if k != i]
def fold_lg(z):
    lg = np.zeros((1, nv)); lg[0, free] = z
    bb, dd = Nm.coeffs(lg); b6, d6 = bb[0, m], dd[0, m]
    if not (b6 * d6 < 0): return None
    if ONLYB and not b6 > 0: return None
    lg[0, i] = np.log(-b6 / d6); return lg[0]
def obj(z):
    lg = fold_lg(z)
    if lg is None: return 1.0
    t = EG @ lg; mx = t.max(); v = np.exp(t - mx) * CG
    return v.sum() / np.abs(v).sum()
rng = np.random.default_rng(int(sys.argv[3]) if len(sys.argv) > 3 else 0)
best = (9, None)
for st in range(int(sys.argv[4]) if len(sys.argv) > 4 else 40):
    z0 = rng.uniform(-3, 3, len(free))
    if fold_lg(z0) is None: continue
    r = minimize(obj, z0, method='Nelder-Mead', options=dict(maxiter=4000, xatol=1e-6, fatol=1e-12))
    if r.fun < best[0]: best = (r.fun, r.x)
print(net, X, 'min normalised G on folds', best[0])
lg = fold_lg(best[1]); print({names[k]: round(float(lg[k]), 2) for k in range(nv - 1)})
bb, dd = Nm.coeffs(lg.reshape(1, -1)); print('type', 'B' if bb[0, m] > 0 else 'C')
