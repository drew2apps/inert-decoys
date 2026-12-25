"""Theorem D at the PUBLISHED Markevich constants (BIOMD0000000026, data/extraction.json), study `sign-lemmas-and-witnesses`.
Exact rational steady states from free (M, MAPKK, MKP3) by the explicit parametrisation (re-derived from the
reactions; same as check `markevich-no-hopf`'s), log grid; at every saddle (p0 < 0) record which decoys satisfy p0 r0 < 0 and W > 0."""
import json, sys, os, math
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..', '..', 'decoy-criterion'))
import qlib
from thmD import from_extraction, mats, red, exact_witness
S, rx = from_extraction('BIOMD0000000026')
d = json.load(open(os.path.join(HERE, '..', '..', '..', 'data', 'extraction.json')))['BIOMD0000000026']
k = [Fr(r['k']) for r in d['reactions']]
k1, k_1, k2, k3, k_3, k4, h1, h_1, h2, h3, h_3, h4, h_4, h5, h6, h_6 = k
N, Y = mats(S, rx)
def ss(M, E, F):
    ME = k1 * M * E / (k_1 + k2); MpF = k2 * ME / h5; Mp = MpF * (h_4 + h5) / (h4 * F)
    MpE = k3 * Mp * E / (k_3 + k4); MppF = k4 * MpE / h2; Mpp = MppF * (h_1 + h2) / (h1 * F)
    Xd = (h2 * MppF + h_3 * Mp * F) / h3; MF = (h5 * MpF + h_6 * M * F) / h6
    v = dict(M=M, Mp=Mp, Mpp=Mpp, MAPKK=E, MKP3=F, M_MAPKK=ME, Mp_MAPKK=MpE, Mpp_MKP3=MppF, Mp_MKP3_dep=Xd, Mp_MKP3=MpF, M_MKP3=MF)
    return [v[s] for s in S]
grid = [Fr(2) ** e for e in range(-6, 13)]
stats = dict(states=0, saddles=0, saddles_fire=0); per = {}; wit = None; examples = []
for M in grid:
    for E in grid[::2]:
        for F in grid:
            x = ss(M, E, F)
            v = [k[j] * math.prod([x[s] ** Y[s][j] for s in range(len(S))]) for j in range(len(rx))]
            assert all(sum(N[a][b] * v[b] for b in range(len(rx))) == 0 for a in range(len(S)))
            J = qlib.jac(N, Y, v, x); p = qlib.charpoly(J); cz, pr = red(p)
            stats['states'] += 1
            if not pr[0] < 0: continue
            stats['saddles'] += 1; fired = []
            for i, X in enumerate(S):
                r = qlib.charpoly(qlib.minor(J, i)); rz, rr = red(r)
                if rz != cz - 1: continue
                W = pr[1] * rr[0] - pr[0] * rr[1]
                c = per.setdefault(X, [0, 0, 0]); c[0] += 1
                if rr[0] > 0:
                    c[1] += 1
                    if W > 0:
                        c[2] += 1; fired.append(X)
                        if wit is None and X == 'M_MKP3':
                            wit = exact_witness(S, rx, N, Y, v, x, J, p, r, X)
            stats['saddles_fire'] += bool(fired)
            if len(examples) < 3: examples.append(dict(free=[str(M), str(E), str(F)], fired=fired, totals=[str(sum(x[i] for i in idx)) for idx in ([0, 1, 2, 5, 6, 7, 8, 9, 10], [3, 5, 6], [4, 7, 8, 9, 10])]))
out = dict(stats=stats, per_X=per, examples=examples, witness_M_MKP3=wit)
json.dump(out, open(os.path.join(HERE, 'pub26.json'), 'w'), indent=1)
print(json.dumps(stats), json.dumps(per)); print(examples[:2])
print('witness M_MKP3:', None if wit is None else {kk: wit[kk] for kk in ('ok', 'omega', 'q1_exact', 'divisible', 'rest_hurwitz', 'alpha', 'beta')})
