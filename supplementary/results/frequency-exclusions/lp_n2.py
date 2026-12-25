"""LP: low-frequency claim at fold states. G := a5^2 + h_X (a4 d6 - a5 d5) > 0 on {a6 = 0, d6 < 0}.
(G = N2/(-d6) evaluated at the fold; N2 > 0 <=> the double-zero branch lies on the saddle side.)
Certificate: s0*(-G) + s1*(-d6) + s2*(-d6)(-G) + mu*a6 <= 0 coefficientwise, s1 != 0 normalised -> no point with
 a6 = 0, d6 < 0, G <= 0. usage: python3 lp_n2.py NET X K [nomd6]"""
import sys, time, pickle, numpy as np
import plib, foldpolys, lp2
net, X, K = sys.argv[1], sys.argv[2], int(sys.argv[3]); nomd6 = 'nomd6' in sys.argv
S, a, b, d, m, i = plib.bd(net, X)
hX = S['H'][i]
G = a[m - 1] ** 2 + hX * (a[m - 2] * d[m] - a[m - 1] * d[m - 1])
fix = {'c1', 'hMp'} if X != 'Mp' else {'c1', 'hM'}
dh = lambda f: foldpolys.dehom(f, S, fix)
G, md6, a6 = dh(G), dh(-d[m]), dh(a[m])
nv = S['ctx'].nvars(); names = S['hn'] + S['cn'] + ['u']
allowed = [k for k, nm in enumerate(names) if nm not in fix and nm != 'u']
print('G terms', len(G), 'neg', sum(1 for c in G.coeffs() if c < 0), flush=True)
gens = [lp2.topoly(-G), lp2.topoly(md6), lp2.topoly(-G * md6)]; kinds = ['pos', 'pos', 'pos']
dG = G.total_degree(); dm = md6.total_degree()
Ms = [lp2.monos(nv, K, allowed), lp2.monos(nv, K + dG - dm, allowed), lp2.monos(nv, K, allowed)]
if nomd6:
    gens, kinds, Ms = gens[:1], kinds[:1], Ms[:1]
supF = set()
for (E, C), M in zip(gens, Ms):
    for mon in M:
        for e in E: supF.add(tuple(int(x) + y for x, y in zip(e, mon)))
Ea = np.array(a6.monoms(), dtype=np.int64); mu = set()
for f in supF:
    D = np.array(f, dtype=np.int64) - Ea
    for r in np.where((D >= 0).all(1))[0]: mu.add(tuple(int(v) for v in D[r]))
gens.append(lp2.topoly(a6)); kinds.append('free'); Ms.append(sorted(mu))
t = time.time()
res, labels, A, nrow, ncol = lp2.search(gens, kinds, Ms, norm={0} if nomd6 else {1})
print(net, X, 'K', K, 'nomd6' if nomd6 else '', 'rows', nrow, 'cols', ncol, 'status', res.status, 'delta', None if res.x is None else res.x[-1], round(time.time() - t, 1), 's', flush=True)
if res.status == 0 and res.x[-1] > 0:
    pickle.dump(dict(x=res.x, labels=labels, net=net, X=X, K=K, fix=sorted(fix), nomd6=nomd6), open(f'lpn2_{net}_{X}_{K}.pkl', 'wb'))
