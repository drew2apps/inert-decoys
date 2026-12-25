"""check `sign-lemmas-and-witnesses` H5: independent sampling of Theorem-D firing on the 3-site cycle and on Markevich (all rate constants),
own flux sampler (positive kernel vectors from random LPs with v >= 1, exact rational re-projection), own char polys;
exact decoy Hopf witness (with transversality) for one firing case. Usage: t_h5b.py nsite3|BIOMD0000000026 nsamp seed"""
import sys, os, json, random
from fractions import Fraction as Fr
import numpy as np
from scipy.optimize import linprog
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_bt import nullspace, T, charpoly, stoich
from check_beyond import load, jac, minor, nz, witness, fluxes
name, ns, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); rng = np.random.default_rng(seed); random.seed(seed)
if name == 'nsite3':
    S = ['M0', 'M1', 'M2', 'M3', 'E', 'F', 'M0E', 'M1E', 'M2E', 'M1F', 'M2F', 'M3F']
    rx = []
    for i in range(3):
        rx += [('M%d+E' % i, 'M%dE' % i), ('M%dE' % i, 'M%d+E' % (i + 1)), ('M%d+F' % (i + 1), 'M%dF' % (i + 1)), ('M%dF' % (i + 1), 'M%d+F' % i)]
    N, Y = stoich(S, rx)
else:
    S, N, Y, _ = load(name)
nr = len(N[0]); K = nullspace(N)                      # exact kernel basis (list of vectors)
Km = np.array([[float(e) for e in v] for v in K]).T
def draw():
    for _ in range(100):
        res = linprog(rng.standard_normal(nr), A_eq=np.array(N, float), b_eq=np.zeros(len(N)), bounds=[(1, 50)] * nr, method='highs')
        if res.status != 0: continue
        c, *_ = np.linalg.lstsq(Km, res.x * np.exp(0.5 * rng.standard_normal(nr)) if False else res.x, rcond=None)
        cq = [Fr(float(t)).limit_denominator(97) for t in c]
        v = [sum(cq[j] * K[j][r] for j in range(len(K))) for r in range(nr)]
        if all(e > 0 for e in v): return v
    return None
stats = dict(samples=0, saddles=0, saddle_fires=0, pairs=0, fire=0, r0pos_Wneg=0); per = {}; wit = None; wneg = []; nofire = []
for it in range(ns):
    v = draw()
    if v is None: continue
    x = [Fr(2) ** random.randint(-3, 3) * Fr(random.randint(1, 9), random.randint(1, 9)) for _ in S]
    J = jac(N, Y, v, x); p = charpoly(J); cz = nz(p); pr = p[cz:]; stats['samples'] += 1
    if not pr[0] < 0: continue
    stats['saddles'] += 1; fired = False
    for i, X in enumerate(S):
        r = charpoly(minor(J, i)); rz = nz(r)
        if rz != cz - 1: continue
        rr = r[rz:]; W = pr[1] * rr[0] - pr[0] * rr[1]; d = per.setdefault(X, [0, 0, 0]); d[0] += 1; stats['pairs'] += 1
        if rr[0] > 0:
            d[1] += 1
            if W > 0:
                d[2] += 1; stats['fire'] += 1; fired = True
                if wit is None and X == ('M0' if name == 'nsite3' else 'M_MKP3'):
                    k = [v[j] / __import__('math').prod([x[s] ** Y[s][j] for s in range(len(S))]) for j in range(nr)]
                    wit = witness(S, N, Y, k, x, X)
            else:
                stats['r0pos_Wneg'] += 1; wneg.append(X)
    stats['saddle_fires'] += fired
    if not fired: nofire.append(dict(x=[str(e) for e in x], v=[str(e) for e in v]))
print(name, json.dumps(stats)); print(' per X [saddle pairs, r0>0, fire]:', json.dumps(per)); print(' r0>0 but W<=0 at:', wneg)
print(' witness:', None if wit is None else {a: (str(b) if isinstance(b, Fr) else b) for a, b in wit.items() if a not in ('alpha', 'beta', 'p0', 'r0', 'W')})
print(' saddles where no decoy fires:', len(nofire))
json.dump(dict(stats=stats, per=per, wneg=wneg, nofire=nofire), open('h5b_%s.json' % name, 'w'), indent=1)
