"""Feasibility frontier for decoys at published constants: allow kon down to 1e-7 nM^-1 s^-1 (1e2 M^-1 s^-1).
Constraints kept: koff >= 1e-5 s^-1, decoy total <= 1e4 nM, period <= 6 h. Report, per species, the largest
achievable kon (in M^-1 s^-1) and the design with the shortest period among those with kon >= 1e4 M^-1 s^-1."""
import sys, json, numpy as np; sys.path.insert(0, '.'); import rdlib as L
S = json.load(open('saddles.json')); rng = np.random.default_rng(0); idx = rng.choice(len(S), 300, replace=False)
W = np.logspace(-5, 1, 240); KON = np.logspace(-7, -2, 26)
summary = {}
for X in ['MAPKK', 'MKP3', 'Mpp', 'M_MKP3', 'Mp_MAPKK', 'Mp_MKP3']:
    best_kon = None; best_per = None; n = 0
    for t in idx:
        s = S[t]; x = L.ss(*s['free']); Jc = L.jac_core(x); xX = x[L.IX[X]]
        for w in W:
            ab = L.binder_from_phi(L.Phi(Jc, X, w), w)
            if ab is None: continue
            a, b = ab; per = 2 * np.pi / w
            if per > 6 * 3600: continue
            for kon in KON:
                koff = b - kon * xX
                if koff < 1e-5: break
                z = a / kon; XZ = a * xX / koff; Zt = z + XZ
                if Zt > 1e4: continue
                n += 1
                rec = dict(tot_nM=s['tot'], free=s['free'], w=w, period_min=per / 60, alpha=a, beta=b, kon_per_M_s=kon * 1e9,
                           koff=koff, Kd_nM=koff / kon, Ztot_nM=Zt, bound_frac=XZ / (xX + XZ), x_X_nM=xX)
                if best_kon is None or kon > best_kon['kon_per_M_s'] / 1e9 or (kon == best_kon['kon_per_M_s'] / 1e9 and per < best_kon['period_min'] * 60):
                    best_kon = rec
                if kon >= 1e-5 and (best_per is None or per < best_per['period_min'] * 60): best_per = rec
    summary[X] = dict(n_designs=n, best_kon=best_kon, shortest_period_with_kon_ge_1e4=best_per)
    f = lambda r: None if r is None else {k: (float('%.3g' % v) if isinstance(v, float) else [float('%.4g' % u) for u in v] if isinstance(v, list) else v) for k, v in r.items() if k != 'free'}
    print(X, n, '\n  max kon:', f(best_kon), '\n  shortest period (kon>=1e4/M/s):', f(best_per), flush=True)
json.dump(summary, open('frontier.json', 'w'), default=float, indent=1)
