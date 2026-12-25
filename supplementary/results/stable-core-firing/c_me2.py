import sys, numpy as np, c_polys, itertools
net = sys.argv[1]; X = sys.argv[2]
P = c_polys.polys(net, X); nv = P['S']['ctx'].nvars(); m = P['m']; i = P['i']
def comp(f): return np.array(f.monoms(), float).reshape(-1, nv), np.array([int(c) for c in f.coeffs()], float)
keys = ['G1', 'K1', 'Re', 'Ro', 'De', 'Do']
fs = {k: comp(P[k]) for k in keys}; fs['b6'] = comp(P['b'][m]); fs['d6'] = comp(P['d'][m])
rng = np.random.default_rng(5); acc = {k: [] for k in fs}
for ch in range(60):
    L = np.exp(rng.uniform(-8, 8, size=(4000, nv))); L[:, i] = 1; L[:, -1] = np.exp(rng.uniform(-18, 18, 4000))
    lg = np.log(L); ev = {k: (np.exp(lg @ E.T) * C).sum(1) for k, (E, C) in fs.items()}
    s = ev['K1'] > 0
    for k in fs: acc[k].append(ev[k][s])
ev = {k: np.concatenate(v) for k, v in acc.items()}
print(net, X, 'K1>0:', len(ev['K1']))
pat = {}
for t in range(len(ev['K1'])):
    key = tuple(int(np.sign(ev[k][t])) for k in ['Re', 'Ro', 'De', 'Do', 'b6', 'd6'])
    pat[key] = pat.get(key, 0) + 1
for k, v in sorted(pat.items(), key=lambda z: -z[1]): print('  (Re,Ro,De,Do,b6,d6) signs', k, v)
