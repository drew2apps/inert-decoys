"""How extreme must a stable-core decoy Hopf be? Minimise the spread
 S = max( log2(max x / min x), log2(max c / min c) ) over concentrations x (9 species) and cycle weights c,
subject to: core stable (float Hurwitz) and the binder on X fires at this state (float margin > delta).
Start points: exact witnesses. Output the best float point; exact verification is done separately (c_exact-like)."""
import sys, json, numpy as np
from scipy.optimize import minimize
import clib
net, X, fn, delta = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4])
S = clib.setup(net); a = clib.reduce(clib.coeffs(S)); m = len(a) - 1; nv = S['ctx'].nvars(); n = S['n']; nc = len(S['C']); i = S['sp'].index(X)
A = [(np.array(x.monoms(), float).reshape(-1, nv), np.array([int(c) for c in x.coeffs()], float)) for x in a[1:]]
W = np.exp(np.linspace(-16, 16, 3000)); lam = 1j * W
def state_eval(lgh, lgc, hX0=False):
    lg = np.concatenate([lgh, lgc, [0.0]])
    if hX0: lg = lg.copy(); lg[i] = -700
    return np.array([(np.exp(E @ lg) * C).sum() for E, C in A])
def hurw(co):
    a_ = np.concatenate([[1.0], co]); nn = len(a_) - 1
    if (a_ <= 0).any(): return False
    for k in range(1, nn + 1):
        H = np.array([[a_[2 * (j + 1) - (r + 1)] if 0 <= 2 * (j + 1) - (r + 1) <= nn else 0 for j in range(k)] for r in range(k)])
        if np.linalg.det(H / np.abs(H).max()) <= 0: return False
    return True
def margin(y):
    lgx = y[:n] * np.log(2); lgc = y[n:] * np.log(2)
    lgh = -lgx
    co = state_eval(lgh, lgc)
    if not hurw(co): return -1.0
    # b: h_X -> 0
    lg = np.concatenate([lgh, lgc, [0.0]]); lg0 = lg.copy(); lg0[i] = -700
    b = np.array([(np.exp(E @ lg0) * C).sum() for E, C in A])
    P = lam ** m + sum(co[k - 1] * lam ** (m - k) for k in range(1, m + 1))
    R = lam ** m + sum(b[k - 1] * lam ** (m - k) for k in range(1, m + 1))
    ph = P / R
    return float((np.minimum(-ph.real, ph.imag) / np.abs(ph)).max())
def spread(y):
    return max(y[:n].max() - y[:n].min(), y[n:].max() - y[n:].min())
def obj(y):
    mg = margin(y)
    return spread(y) + 200 * max(0.0, delta - mg)
starts = []
for it in json.load(open(fn)):
    w = it.get('witness', it)
    x = np.array([float(eval(v)) if '/' in v else float(v) for v in w['x'][:n]])
    import qlib
    sp_, rx, cyc = qlib.NETS[net]; N, Y = qlib.matrices(sp_, rx)
    k = [float(eval(v)) if '/' in v else float(v) for v in w['k'][:len(rx)]]
    v = [k[r] * np.prod([x[s] ** Y[s][r] for s in range(n)]) for r in range(len(rx))]
    c = [v[next(r for r in mode if all(r not in o for o in cyc if o is not mode))] for mode in cyc]
    starts.append(np.concatenate([np.log2(x), np.log2(c)]))
best = None
for y0 in starts:
    y0 = y0 - y0[:n].mean() * 0  # keep
    print('start spread %.2f margin %.4f' % (spread(y0), margin(y0)), flush=True)
    y = y0
    for rnd in range(6):
        r = minimize(obj, y, method='Nelder-Mead', options=dict(maxfev=4000, xatol=1e-3, fatol=1e-6, adaptive=True))
        y = r.x
    mg = margin(y)
    print('  -> spread %.3f margin %.4f' % (spread(y), mg), flush=True)
    if mg > 0 and (best is None or spread(y) < best[0]): best = (spread(y), y.tolist(), mg)
json.dump(dict(net=net, X=X, best=best), open('spread_%s_%s.json' % (net, X), 'w'), indent=1)
print('BEST spread', best[0] if best else None)
