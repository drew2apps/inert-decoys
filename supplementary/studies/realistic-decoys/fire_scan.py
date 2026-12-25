"""For each saddle (saddles.json) and each species X, find frequencies w where an inert decoy on X gives +-iw
(quadrant criterion), and the physically realisable binders. Feasibility: kon in [1e-4, 1e-2] nM^-1 s^-1
(1e5-1e7 M^-1 s^-1), koff >= 1e-5 s^-1, decoy total <= 1e4 nM, period <= 6 h."""
import sys, json, numpy as np; sys.path.insert(0, '.'); import rdlib as L
S = json.load(open('saddles.json'))
rng = np.random.default_rng(0); idx = rng.choice(len(S), size=min(300, len(S)), replace=False)
W = np.logspace(-6, 1.5, 300)
KON = np.logspace(-4, -2, 9)
res = {X: dict(fire=0, feas=0, best=None) for X in L.SP}
for t in idx:
    s = S[t]; x = L.ss(*s['free']); Jc = L.jac_core(x)
    for X in L.SP:
        fired = False; xX = x[L.IX[X]]
        for w in W:
            ab = L.binder_from_phi(L.Phi(Jc, X, w), w)
            if ab is None: continue
            fired = True; a, b = ab
            for kon in KON:
                koff = b - kon * xX
                if koff < 1e-5: continue
                z = a / kon; XZ = a * xX / koff; Zt = z + XZ; per = 2 * np.pi / w
                if Zt <= 1e4 and per <= 6 * 3600:
                    rec = dict(state=s['tot'], free=s['free'], w=w, period_min=per / 60, alpha=a, beta=b, kon=kon, koff=koff,
                               Kd_nM=koff / kon, Ztot=Zt, bound_frac=XZ / (xX + XZ), xX=xX)
                    res[X]['feas'] += 1
                    if res[X]['best'] is None or Zt < res[X]['best']['Ztot']: res[X]['best'] = rec
        res[X]['fire'] += fired
for X, r in res.items(): print(X, 'fires at', r['fire'], '/', len(idx), 'saddles; feasible (state,w,kon) triples', r['feas'],
                               '' if r['best'] is None else {k: (round(v, 4) if isinstance(v, float) else v) for k, v in r['best'].items() if k not in ('free',)})
json.dump({'n_saddles': len(idx), 'res': res}, open('fire_scan.json', 'w'), default=float)
