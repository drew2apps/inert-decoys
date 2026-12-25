"""Restrict to cell-like totals (ERK 300-1000 nM, MEK 300-1400 nM, MKP3 50-600 nM; Fujioka 2006 order of magnitude)
and report the best achievable decoy kon for each target species."""
import sys, json, numpy as np; sys.path.insert(0, '.'); import rdlib as L
g = np.logspace(-1, 4, 55); rows = []
for M in g:
    for E in g:
        for F in g:
            x = L.ss(M, E, F); T = L.totals(x)
            if not (300 <= T['ERK'] <= 1000 and 300 <= T['MEK'] <= 1400 and 50 <= T['MKP'] <= 600): continue
            nu, _ = L.n_unstable(L.jac_core(x), 3)
            if nu == 1: rows.append((M, E, F, T['ERK'], T['MEK'], T['MKP']))
print('cell-range saddles:', len(rows))
W = np.logspace(-5, 1, 240); best = {}
for (M, E, F, *T) in rows:
    x = L.ss(M, E, F); Jc = L.jac_core(x)
    for X in L.SP:
        xX = x[L.IX[X]]
        for w in W:
            ab = L.binder_from_phi(L.Phi(Jc, X, w), w)
            if ab is None: continue
            a, b = ab; per = 2 * np.pi / w
            if per > 6 * 3600: continue
            kon = min(1e-2, (b - 1e-5) / xX)
            if kon <= 0: continue
            koff = b - kon * xX; z = a / kon; XZ = a * xX / koff; Zt = z + XZ
            if Zt > 2000: continue
            rec = dict(X=X, tot=[float(v) for v in T], period_min=per / 60, kon_per_M_s=kon * 1e9, koff=koff, Kd_nM=koff / kon,
                       Ztot_nM=Zt, bound_frac=XZ / (xX + XZ), x_X_nM=xX)
            if X not in best or kon > best[X]['kon_per_M_s'] / 1e9: best[X] = rec
for X, r in sorted(best.items(), key=lambda kv: -kv[1]['kon_per_M_s']):
    print(f"{X:12s} kon<= {r['kon_per_M_s']:.3g} /M/s  Kd {r['Kd_nM']:.3g} nM  koff {r['koff']:.2g} /s  Ztot {r['Ztot_nM']:.0f} nM  bound {r['bound_frac']:.3f}  period {r['period_min']:.0f} min  x_X {r['x_X_nM']:.3g} nM  totals {np.round(r['tot'],0)}")
json.dump(dict(n=len(rows), best=best), open('cell_range.json', 'w'), default=float, indent=1)
