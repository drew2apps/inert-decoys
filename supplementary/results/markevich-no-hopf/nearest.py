"""check `markevich-no-hopf`: oscillatory states (exactly confirmed) with totals closest to the published (500, 50, 100) nM, at A and B."""
import sys, os, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from scipy.optimize import minimize
from rmodel import ss, Jred, kdict_to_vec, totals
from kpts import kpoint
from exact import classify
res = {}
for tag, fn in [('A', 'cert_pubtotals_026.json'), ('B', 'cert_near_026.json')]:
    ks, x0 = kpoint(fn); df = {a: float(b) for a, b in ks.items()}; k = kdict_to_vec(df)
    c = np.log10([x0[0], x0[3], x0[4]]); rng = np.random.default_rng(3); z = c + rng.uniform(-3, 3, (60000, 3))
    X = ss(10 ** z[:, 0], 10 ** z[:, 1], 10 ** z[:, 2], df); ev = np.linalg.eigvals(Jred(X, k)); mag = np.abs(ev)
    rhp = ev.real > 1e-10 * mag; cpx = np.abs(ev.imag) > 1e-8 * mag
    cand = np.where((mag.max(-1) < 1e8) & (rhp.sum(-1) == 2) & ((rhp & cpx).sum(-1) == 2))[0]
    dist = np.abs(np.log10(totals(X[cand]) / [500, 50, 100])).max(-1)
    best = None
    for j in np.argsort(dist)[:10]:
        i = cand[j]
        if classify(*(Fr(float(10 ** v)) for v in z[i]), ks).get('osc'):
            best = (float(dist[j]), totals(X[i]).round(1).tolist()); break
    # pull toward published totals: minimise distance subject to float-osc, then exact-confirm
    def obj(zz):
        x = ss(*(10 ** zz), df); e = np.linalg.eigvals(Jred(x[None], k))[0]; m = np.abs(e)
        r = e.real > 1e-10 * m; cp = np.abs(e.imag) > 1e-8 * m
        ok = (r.sum() == 2) and ((r & cp).sum() == 2) and (m.max() < 1e8)
        return np.abs(np.log10(totals(x) / [500, 50, 100])).max() + (0 if ok else 10)
    zz = z[cand[np.argsort(dist)[0]]]; r = minimize(obj, zz, method='Nelder-Mead', options=dict(xatol=1e-6, fatol=1e-9, maxiter=2000))
    ok = classify(*(Fr(float(10 ** v)) for v in r.x), ks).get('osc')
    xr = ss(*(10 ** r.x), df)
    res[tag] = dict(sample_best=best, optimised=dict(dist=float(r.fun), totals=totals(xr).round(2).tolist(), exact_osc=bool(ok)))
    print(tag, res[tag], flush=True)
json.dump(res, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'nearest.json'), 'w'), indent=1)
