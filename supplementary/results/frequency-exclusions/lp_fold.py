"""LP: no fold state (a6 = 0) of NET fires for binder target X: {a6 = 0, F1 > 0, F2 > 0} empty on the positive orthant.
usage: python3 lp_fold.py NET X K (K = degree of the nonneg multipliers of F1, F2)"""
import sys, time, json, pickle, numpy as np
import foldpolys, lp2
net, X, K = sys.argv[1], sys.argv[2], int(sys.argv[3])
extra = sys.argv[4:]          # optional extra pos generators: 'md6' (-d6), 'b6'
Fd = foldpolys.fold(net, X); S = Fd['S']; nv = S['ctx'].nvars()
fix = {'c1', 'hMp'} if X != 'Mp' else {'c1', 'hM'}
F1 = foldpolys.dehom(Fd['F1'], S, fix); F2 = foldpolys.dehom(Fd['F2'], S, fix); a6 = foldpolys.dehom(Fd['a6'], S, fix)
names = S['hn'] + S['cn'] + ['u']
allowed = [k for k, nm in enumerate(names) if nm not in fix]
gens = [lp2.topoly(F1), lp2.topoly(F2)]; kinds = ['pos', 'pos']; Ms = [lp2.monos(nv, K, allowed), lp2.monos(nv, K, allowed)]
# free multiplier support for a6: all f - g with f in supp(sigma*F), g in supp(a6)
supF = set()
for (E, C), M in zip(gens, Ms):
    for mon in M:
        for e in E: supF.add(tuple(int(x) + y for x, y in zip(e, mon)))
Ea = np.array(a6.monoms(), dtype=np.int64)
mu = set()
for f in supF:
    fa = np.array(f, dtype=np.int64)
    D = fa - Ea
    for r in np.where((D >= 0).all(1))[0]: mu.add(tuple(int(v) for v in D[r]))
gens.append(lp2.topoly(a6)); kinds.append('free'); Ms.append(sorted(mu))
for ex in extra:
    g = foldpolys.dehom(-Fd['d6'] if ex == 'md6' else Fd['b6'], S, fix)
    gens.append(lp2.topoly(g)); kinds.append('pos'); Ms.append(lp2.monos(nv, K + 8, allowed))
t = time.time()
res, labels, A, nrow, ncol = lp2.search(gens, kinds, Ms, norm={0, 1})
print(net, X, 'K', K, extra, 'rows', nrow, 'cols', ncol, 'status', res.status, res.message[:60], 'delta', None if res.x is None else res.x[-1], round(time.time() - t, 1), 's', flush=True)
if res.status == 0:
    pickle.dump(dict(x=res.x, labels=labels, net=net, X=X, K=K, fix=sorted(fix), extra=extra), open(f'lpfold_{net}_{X}_{K}.pkl', 'wb'))
