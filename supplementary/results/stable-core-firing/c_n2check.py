"""(i) all float stable-fire candidates: sign of N2; (ii) per species: is N2 >= 0 whenever b6 > 0 (any d6)?"""
import glob, json, numpy as np, c_polys
P = {}
def get(net, X):
    if (net, X) not in P: P[(net, X)] = c_polys.polys(net, X)
    return P[(net, X)]
def ev(f, nv, L):
    E = np.array(f.monoms(), float).reshape(-1, nv); C = np.array([int(c) for c in f.coeffs()], float)
    return (np.exp(np.log(L) @ E.T) * C).sum(-1)
tot = neg = 0
for fn in glob.glob('cand_*.json'):
    parts = fn[5:-5].split('_'); net = 'NINE_R' if parts[1] == 'R' else 'NINE'; X = parts[2] if net == 'NINE_R' else parts[1]
    for c in json.load(open(fn)):
        Q = get(net, X); nv = Q['S']['ctx'].nvars()
        L = np.array(c['L']); L[-1] = 1.0
        n2 = ev(Q['N2'], nv, L[None, :])[0]; tot += 1; neg += n2 < 0
print('stable-fire float candidates:', tot, ' with N2<0:', neg)
rng = np.random.default_rng(9)
for net in ('NINE', 'NINE_R'):
    for X in ('M', 'Mp', 'E', 'MpE'):
        Q = get(net, X); nv = Q['S']['ctx'].nvars(); m = Q['m']; i = Q['i']
        cnt = [0, 0]
        for ch in range(25):
            L = np.exp(rng.uniform(-8, 8, size=(2000, nv))); L[:, i] = 1; L[:, -1] = 1
            b6 = ev(Q['b'][m], nv, L); n2 = ev(Q['N2'], nv, L)
            cnt[0] += (b6 > 0).sum(); cnt[1] += ((b6 > 0) & (n2 < 0)).sum()
        print(net, X, 'b6>0:', cnt[0], ' N2<0 among them:', cnt[1])
