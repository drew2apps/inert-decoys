"""check `frequency-exclusions` counterexample hunt (computed). usage: check_hunt.py NET MODE [seed] [budget_s]
MODE zeta : X = ME, any state: normalised max_u min(K1, -G1) (> 0 = ME fires at some h_ME)
MODE line : X = M, line-based (h_M eliminated). Type B lines (b6 > 0 > d6): normalised max_u min(F1, F2) of the
 fold state (Pt/R in open Q1 <=> fold fires); other lines: normalised max_u min(K1, -G1) of zeta (> 0 =
 zeta enters Q2; then the Hurwitz margin on the firing ray is reported).
MODE ctrl : X = MpE with the 'line' objective (control: must find stable firing).
Starts: random log-uniform, plus 'corner' starts solved to b6/|b6| = e1, d6/|d6| = e2 (all sign pairs, |e| ~ 1e-3..1e-6)."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import time, json, numpy as np
from scipy.optimize import minimize, least_squares
import check_num as N

net, mode = sys.argv[1], sys.argv[2]; seed = int(sys.argv[3]) if len(sys.argv) > 3 else 0
budget = float(sys.argv[4]) if len(sys.argv) > 4 else 240
X = {'zeta': 'ME', 'line': 'M', 'ctrl': 'MpE'}[mode]
M = N.model(net, X); nv = M['nv']; i = M['i']; LR = 8.0
fix = [N.L.SPEC.index('Mp') if X != 'Mp' else 0, 9]      # dehomogenise: h_Mp = 1, c1 = 1
free = [k for k in range(nv) if k not in fix and not (mode != 'zeta' and k == i)]
rng = np.random.default_rng(seed)

def full(y, hX=1.0):
    x = np.ones(nv); x[free] = np.exp(np.clip(y, -40, 40))
    if mode != 'zeta': x[i] = hX
    return x

def KG(b, d, u):
    """K1, G1 and their term-wise absolute normalisers at u (polynomials in u)."""
    Re = b[6] - b[4] * u + b[2] * u**2 - u**3; Ro = b[5] - b[3] * u + b[1] * u**2
    De = d[6] - d[4] * u + d[2] * u**2;       Do = d[5] - d[3] * u + d[1] * u**2
    aRe = abs(b[6]) + abs(b[4]) * u + abs(b[2]) * u**2 + u**3; aRo = abs(b[5]) + abs(b[3]) * u + abs(b[1]) * u**2
    aDe = abs(d[6]) + abs(d[4]) * u + abs(d[2]) * u**2;        aDo = abs(d[5]) + abs(d[3]) * u + abs(d[1]) * u**2
    K1 = Do * Re - De * Ro; G1 = Re * De + u * Ro * Do
    return K1 / (aDo * aRe + aDe * aRo), G1 / (aRe * aDe + u * aRo * aDo)

def thr_of(b, d):
    w = N.wgrid(b); m, z = N.zeta_margin(b, d, w); q = m > 0
    if not q.any(): return None, float(np.nanmax(m))
    j = np.argmin(np.where(q, -1.0 / np.where(z.real < 0, z.real, -1e-300), np.inf))
    lo, hi = np.log(w[max(j - 1, 0)]), np.log(w[min(j + 1, len(w) - 1)])
    def f(lw):
        mm, zz = N.zeta_margin(b, d, np.array([np.exp(lw)]))
        return -1.0 / zz.real[0] if (mm[0] > 0) else np.inf
    from scipy.optimize import minimize_scalar
    r = minimize_scalar(f, bounds=(lo, hi), method='bounded', options=dict(xatol=1e-10))
    return min(r.fun, f(np.log(w[j]))), float(np.nanmax(m))

def obj(y):
    x = full(y); b, d = N.bdval(M, x)
    if mode == 'zeta':
        u = np.concatenate([[0.0], N.wgrid(b) ** 2]); K, Gn = KG(b, d, u); m = np.minimum(K, -Gn)
        j = int(np.nanargmax(m)); return float(m[j]), dict(u=float(u[j] / b[1] ** 2))
    u = np.concatenate([[0.0], N.wgrid(b) ** 2])
    if b[6] > 0 > d[6]:                      # type B: the fold state must not fire (Pt/R in open Q1 forbidden)
        tf = -b[6] / d[6]; a = b + tf * d
        Re = b[6] - b[4] * u + b[2] * u**2 - u**3; Ro = b[5] - b[3] * u + b[1] * u**2
        Pe = a[5] - a[3] * u + a[1] * u**2;      Po = a[4] - a[2] * u + u**2
        aRe = abs(b[6]) + abs(b[4]) * u + abs(b[2]) * u**2 + u**3; aRo = abs(b[5]) + abs(b[3]) * u + abs(b[1]) * u**2
        aPe = abs(a[5]) + abs(a[3]) * u + abs(a[1]) * u**2;        aPo = abs(a[4]) + abs(a[2]) * u + u**2
        F1 = (Pe * Re + u * Po * Ro) / (aPe * aRe + u * aPo * aRo); F2 = (Po * Re - Pe * Ro) / (aPo * aRe + aPe * aRo)
        m = np.minimum(F1, F2); j = int(np.nanargmax(m))
        return float(m[j]), dict(type='B', u=float(u[j] / b[1] ** 2), tf=float(tf), F2_0=float(F2[0]))
    K, Gn = KG(b, d, u); m = np.minimum(K, -Gn); j = int(np.nanargmax(m))
    info = dict(type='A', u=float(u[j] / b[1] ** 2))
    if m[j] > 0:                              # zeta in Q2: check stability on the firing ray
        thr, _ = thr_of(b, d); info['thr'] = thr
        info['stab_max'] = max(N.stab(b + t * d) for t in thr * (1 + np.logspace(-6, 8, 45)))
    return float(m[j]), info

def corner_start(y0, e1, e2):
    def res(y):
        x = full(y); b, d = N.bdval(M, x)
        return [b[6] / M['nb6'](*x) - e1, d[6] / M['nd6'](*x) - e2, *(1e-3 * (y - y0))]
    r = least_squares(res, y0, xtol=1e-12, ftol=1e-12, max_nfev=400)
    return r.x, np.abs(r.fun[:2]).max()

t0 = time.time(); res = []
# random phase
Y = rng.uniform(-LR, LR, size=(3000, len(free)))
for y in Y:
    v, info = obj(y); res.append((v, y, 'rand'))
    if time.time() - t0 > budget * 0.25: break
nrand = len(res)
# corner phase
ncorner = 0; worst_corner = []
while time.time() - t0 < budget * 0.55:
    y0 = rng.uniform(-LR / 2, LR / 2, size=len(free)); ee = 10.0 ** rng.uniform(-6, -3, 2) * rng.choice([-1, 1], 2)
    y, err = corner_start(y0, *ee)
    if err > 1e-2 * max(abs(ee)): continue
    v, info = obj(y); res.append((v, y, 'corner')); ncorner += 1
res.sort(key=lambda r: -r[0])
# local maximisation from the best starts
best = res[0]; nloc = 0
for v0, y0, kind in res[:12]:
    if time.time() - t0 > budget: break
    r = minimize(lambda y: -obj(y)[0], y0, method='Nelder-Mead', options=dict(maxfev=400, xatol=1e-4, fatol=1e-7))
    nloc += 1
    if -r.fun > best[0]: best = (-r.fun, r.x, kind + '+NM')
v, info = obj(best[1]); x = full(best[1], info.get('hX', 1.0)); b, d = N.bdval(M, x)
out = dict(net=net, mode=mode, X=X, seed=seed, n_random=nrand, n_corner=ncorner, n_local=nloc, best=v, kind=best[2],
           info=info, b6n=float(b[6] / M['nb6'](*x)), d6n=float(d[6] / M['nd6'](*x)), x=list(map(float, x)),
           top_start=[float(r[0]) for r in res[:5]], secs=round(time.time() - t0))
print(json.dumps({k: out[k] for k in out if k != 'x'}))
json.dump(out, open(f'hunt_{net}_{mode}_{seed}.json', 'w'))
