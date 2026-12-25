import sys, numpy as np, c_polys
net = sys.argv[1]; X = sys.argv[2]
P = c_polys.polys(net, X); nv = P['S']['ctx'].nvars(); m = P['m']; i = P['i']
def comp(f): return np.array(f.monoms(), float).reshape(-1, nv), np.array([int(c) for c in f.coeffs()], float)
fs = dict(G1=comp(P['G1']), K1=comp(P['K1']), b6=comp(P['b'][m]), d6=comp(P['d'][m]), R2=comp(P['R2']))
rng = np.random.default_rng(1)
acc = {k: [] for k in fs}
for ch in range(50):
    L = np.exp(rng.uniform(-8, 8, size=(4000, nv))); L[:, i] = 1; L[:, -1] = np.exp(rng.uniform(-16, 16, 4000))
    lg = np.log(L); ev = {k: (np.exp(lg @ E.T) * C).sum(1) for k, (E, C) in fs.items()}
    s = ev['K1'] > 0
    for k in fs: acc[k].append(ev[k][s])
ev = {k: np.concatenate(v) for k, v in acc.items()}
print('K1>0 samples', len(ev['K1']), ' b6>0:', (ev['b6'] > 0).sum(), ' d6>0:', (ev['d6'] > 0).sum(), ' G1<0:', (ev['G1'] < 0).sum(),
      ' min G1/R2 :', (ev['G1'] / ev['R2']).min())
