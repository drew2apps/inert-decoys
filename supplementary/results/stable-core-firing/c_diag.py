"""Diagnostics: per species, sign of N2 (low-frequency side of the Hopf branch at the double-zero point; c2 = N2/b6^3),
and for ME/MppF whether zeta ever enters the upper half plane / left half plane."""
import sys, numpy as np, c_polys
net, NS, seed, LR = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
def comp(f, nv):
    return np.array(f.monoms(), float).reshape(-1, nv), np.array([int(c) for c in f.coeffs()], float)
rng = np.random.default_rng(seed)
for X in sys.argv[5].split(','):
    P = c_polys.polys(net, X); nv = P['S']['ctx'].nvars(); m = P['m']; i = P['i']
    fs = {k: comp(P[k] if k in P else None, nv) for k in ['N2', 'G1', 'K1']}
    fs['b6'] = comp(P['b'][m], nv); fs['d6'] = comp(P['d'][m], nv)
    evs = []
    for ch in range(NS // 4000):
        L = np.exp(rng.uniform(-LR, LR, size=(4000, nv))); L[:, i] = 1
        L[:, -1] = np.exp(rng.uniform(-12, 12, 4000))
        lg = np.log(L)
        evs.append({k: (np.exp(lg @ E.T) * C).sum(1) for k, (E, C) in fs.items()})
    ev = {k: np.concatenate([e[k] for e in evs]) for k in fs}
    sad = (ev['b6'] > 0) & (ev['d6'] < 0)
    print(net, X, 'b6>0,d6<0:', sad.sum(), ' N2<0 there:', int((ev['N2'][sad] < 0).sum()),
          '| K1>0:', int((ev['K1'] > 0).sum()), ' G1<0:', int((ev['G1'] < 0).sum()), ' both:', int(((ev['K1'] > 0) & (ev['G1'] < 0)).sum()), 'of', NS)
