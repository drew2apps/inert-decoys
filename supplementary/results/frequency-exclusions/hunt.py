"""Counterexample hunt (computed search; any hit is re-decided exactly by exact_check.py).
ME / MppF ('any' mode): look for zeta = D/R in the open second quadrant at some w > 0 (fires at every large h_X).
M / Mpp ('stable' mode): look for stable-state firing: on lines with d6 >= 0 (stable states unbounded) zeta in open Q2;
on lines with b6 > 0 > d6 the fold state h_X = t_f fires (Pt/R in open Q1) -- then states just below t_f fire too.
Random log-uniform states over [-LR, LR] (and random per-coordinate spreads), frequency grid 10^[-9,6] x scale,
then Nelder-Mead from the 20 best. Prints the best raw margin min(.,.)/|.| (> 0 = candidate)."""
import sys, json, numpy as np, plib
from scipy.optimize import minimize
net, X, mode, LR, NS, seed = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
Nm = plib.Num(net, X); m = Nm.m; nv = Nm.nv; i = Nm.i; rng = np.random.default_rng(seed)
W = np.logspace(-6, 5, 1100)
free = [k for k in range(nv - 1) if k != i]


def _eo(co, u):
    mdeg = len(co) - 1; Pe = np.zeros_like(u); Po = np.zeros_like(u)
    for k, c in enumerate(co):
        e = mdeg - k
        if e % 2 == 0: Pe = Pe + c * (-u) ** (e // 2)
        else: Po = Po + c * (-u) ** ((e - 1) // 2)
    return Pe, Po


def score(lgrow, wgrid=W):
    """normalised polynomial margins at u = w^2 (no division by w): > 0 means a candidate firing."""
    bb, dd = Nm.coeffs(lgrow.reshape(1, -1)); b, d = bb[0], dd[0]; b6, d6 = b[m], d[m]
    if not np.all(np.isfinite(b)) or not np.all(np.isfinite(d)): return -9.0, None
    sc = abs(b[1]) + 1e-300; w = wgrid * sc; u = w * w
    Re, Ro = _eo(b, u)
    if mode == 'stable' and b6 > 0 and d6 < 0:
        t = -b6 / d6; a = b + t * d
        Ae, Ao = _eo(a[:m], u)
        X1 = Ae * Re + u * Ao * Ro; X2 = (Ao * Re - Ae * Ro) * sc
    else:
        if mode == 'stable' and not (d6 > 0 or (d6 == 0 and b6 > 0)):
            return -9.0, None
        dz = d.copy(); dz[0] = 0
        De, Do = _eo(dz, u)
        X1 = (Do * Re - De * Ro) * sc; X2 = -(Re * De + u * Ro * Do)
    nrm = np.sqrt(X1 * X1 + X2 * X2) + 1e-300
    g = np.minimum(X1, X2) / nrm
    if not np.isfinite(g).any(): return -9.0, None
    k = int(np.nanargmax(g))
    return float(g[k]), float(wgrid[k] * sc)


best = []
for ch in range(0, NS, 1000):
    lg = rng.uniform(-LR, LR, size=(1000, nv)) * rng.uniform(0.2, 1.0, size=(1000, 1))
    lg[:, i] = 0; lg[:, -1] = 0
    for s in range(1000):
        g, w = score(lg[s])
        if g > -1:
            best.append((g, lg[s].copy(), w))
    best.sort(key=lambda z: -z[0]); best = best[:20]
print(net, X, mode, 'LR', LR, 'random phase best', [round(b[0], 6) for b in best[:5]], flush=True)
opt = []
for g0, lg0, w0 in best:
    f = lambda z: -score(np.concatenate([z[:i], [0.0], z[i:], [0.0]]) if False else _emb(z))[0]
    def _emb(z):
        v = np.zeros(nv); v[free] = np.clip(z, -LR, LR); return v
    f = lambda z: -score(_emb(z))[0]
    r = minimize(f, lg0[free], method='Nelder-Mead', options=dict(maxiter=1500, xatol=1e-5, fatol=1e-10))
    v = _emb(r.x); gg, ww = score(v); opt.append((gg, v.tolist(), ww))
opt.sort(key=lambda z: -z[0])
print(net, X, mode, 'after Nelder-Mead best', [round(o[0], 6) for o in opt[:5]], ' max |log| of best', round(float(np.max(np.abs(opt[0][1]))), 2), flush=True)
json.dump(dict(net=net, X=X, mode=mode, LR=LR, top=opt[:10]), open(f'hunt_{net}_{X}_{mode}_{int(LR)}_{seed}.json', 'w'))
