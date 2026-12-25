"""Why are decoys on free MEK (MAPKK), MKP3, Mpp infeasible? For each firing (saddle, w) report the binding
constraint: kon_max = beta/x_X (needed so koff>=0), minimal bound fraction kappa/(1+kappa), kappa=alpha/beta, and period."""
import sys, json, numpy as np; sys.path.insert(0, '.'); import rdlib as L
S = json.load(open('saddles.json')); rng = np.random.default_rng(0); idx = rng.choice(len(S), 300, replace=False)
W = np.logspace(-6, 1.5, 300); out = {}
for X in ['MAPKK', 'MKP3', 'Mpp', 'Mp_MAPKK', 'Mp_MKP3', 'M_MKP3']:
    rows = []
    for t in idx:
        s = S[t]; x = L.ss(*s['free']); Jc = L.jac_core(x); xX = x[L.IX[X]]
        for w in W:
            ab = L.binder_from_phi(L.Phi(Jc, X, w), w)
            if ab is None: continue
            a, b = ab; k = a / b
            rows.append((w, 2 * np.pi / w / 60, b / xX, k / (1 + k), b, xX))
    r = np.array(rows)
    if len(r) == 0: print(X, 'none'); continue
    # best period with kon_max >= 1e-4 (koff>=0 possible with physical kon)
    ok = r[:, 2] >= 1e-4
    print(f"{X:10s} n={len(r):5d} period_min [{r[:,1].min():.3g},{r[:,1].max():.3g}] kon_max med {np.median(r[:,2]):.2g} max {r[:,2].max():.2g} "
          f"minBF med {np.median(r[:,3]):.3f} min {r[:,3].min():.3f}; rows with kon_max>=1e-4: {ok.sum()}" +
          (f", their period_min [{r[ok,1].min():.3g},{r[ok,1].max():.3g}]" if ok.any() else ''))
    out[X] = r.tolist()
json.dump(out, open('diagnose.json', 'w'))
