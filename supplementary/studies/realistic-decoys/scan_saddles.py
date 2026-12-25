"""Kill test K1: does the Markevich model at published constants have saddle (bistable) states with totals in a
realistic range (ERK, MEK, MKP3 totals each in [10, 5000] nM)? Grid over free (M, MAPKK, MKP3)."""
import sys, json, numpy as np; sys.path.insert(0, '.'); import rdlib as L
g = np.logspace(-1, 4, 40)
out = []
for M in g:
    for E in g:
        for F in g:
            x = L.ss(M, E, F); T = L.totals(x)
            if not all(10 <= T[k] <= 5000 for k in T): continue
            nu, ev = L.n_unstable(L.jac_core(x), 3)
            if nu >= 1: out.append(dict(free=[M, E, F], tot=[float(T['ERK']), float(T['MEK']), float(T['MKP'])], nu=nu))
print(len(out), 'unstable states; nu counts', {n: sum(o['nu'] == n for o in out) for n in (1, 2, 3)})
if out:
    T = np.array([o['tot'] for o in out]); print('ERK', T[:, 0].min(), T[:, 0].max(), 'MEK', T[:, 1].min(), T[:, 1].max(), 'MKP', T[:, 2].min(), T[:, 2].max())
json.dump(out, open('saddles.json', 'w'))
