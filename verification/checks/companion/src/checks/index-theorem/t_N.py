"""check `index-theorem` test of Theorem N on random small conservative mass-action networks (own generator, own exact code).
For every positive steady state sampled (convex parameters) and every X with r_X losing exactly one zero root
(X in the support of a law, r0 != 0), with p, r_X having no imaginary roots:
 claim: X does not fire => nR(r) - nR(p) == [p0 r0 < 0].
Also: for a subset of firing cases, the binder is realised from reactions and Q1 / (l^2+w^2) | chi_ext checked.
Usage: python3 -I t_N.py seed n_nets states_per_net"""
import sys, os, json, random, time, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import numpy as np, sympy as sp
from scipy.optimize import linprog
from checklib import *

seed, NN, NS = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
rng = random.Random(seed); nrng = np.random.default_rng(seed)

def gen_net():
    n = rng.choice([3, 3, 4, 4, 5])
    S = ['S%d' % i for i in range(n)]
    wt = [rng.choice([1, 1, 2]) for _ in S]
    cx = [(i,) for i in range(n)] + [tuple(sorted(c)) for c in itertools.combinations_with_replacement(range(n), 2)]
    pairs = [(a, b) for a in cx for b in cx if a != b and sum(wt[i] for i in a) == sum(wt[i] for i in b)]
    if len(pairs) < 3: return None
    auto = [(a, b) for a, b in pairs if len(a) == 2 and len(b) == 2 and set(a) & set(b)]
    m = rng.randint(3, min(8, len(pairs)))
    rx = list(set(rng.sample(pairs, m) + (rng.sample(auto, min(len(auto), rng.randint(0, 3))) if auto else [])))
    rxs = [('+'.join(S[i] for i in a), '+'.join(S[i] for i in b)) for a, b in rx]
    return S, rxs

def interior_flux(N):
    nr = len(N[0]); A = np.array(N, float)
    # max t: N v = 0, v_i >= t, sum v = 1
    c = np.zeros(nr + 1); c[-1] = -1
    Aeq = np.hstack([A, np.zeros((len(N), 1))]); Aeq = np.vstack([Aeq, np.append(np.ones(nr), 0)])
    beq = np.append(np.zeros(len(N)), 1)
    Aub = np.hstack([-np.eye(nr), np.ones((nr, 1))]); bub = np.zeros(nr)
    r = linprog(c, A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=beq, bounds=[(0, None)] * (nr + 1), method='highs')
    if r.status != 0 or r.x[-1] < 1e-6: return None
    K = sp.Matrix(N).nullspace()
    Kf = np.array([[float(e) for e in col] for col in K]).T
    KQ = [[Fr(int(sp.fraction(e)[0]), int(sp.fraction(e)[1])) for e in col] for col in K]
    v0 = r.x[:-1]
    verts = []
    for _ in range(2 * nr):
        rr = linprog(nrng.standard_normal(nr), A_eq=np.vstack([A, np.ones(nr)]), b_eq=np.append(np.zeros(len(N)), 1),
                     bounds=[(0, None)] * nr, method='highs')
        if rr.status == 0: verts.append(rr.x)
    def draw():
        for _ in range(50):
            lam = nrng.dirichlet(np.ones(len(verts) + 1))
            vf = lam[0] * v0 + sum(l * vv for l, vv in zip(lam[1:], verts))
            cf = np.linalg.lstsq(Kf, vf, rcond=None)[0]
            cq = [Fr(float(e)).limit_denominator(64) for e in cf]
            v = [sum((KQ[k][j] * cq[k] for k in range(len(KQ))), Fr(0)) for j in range(nr)]
            if all(e > 0 for e in v): return v
        return None
    return draw

def randx(n): return [Fr(2) ** rng.randint(-3, 3) * Fr(rng.randint(1, 9), rng.randint(1, 9)) for _ in range(n)]

stats = dict(nets=0, states=0, pairs=0, skipped_imag=0, fires=0, viol=0, q1_checked=0, q1_ok=0, div_ok=0,
             by=dict())
viol = []; t0 = time.time()
while stats['nets'] < NN and time.time() - t0 < float(os.environ.get('TN_TBUDGET', '500')):  # wall-clock cap (env; unlimited in the full item)
    g = gen_net()
    if g is None: continue
    S, rx = g; N, Y = mats(S, rx)
    try: draw = interior_flux(N)
    except Exception: draw = None
    if draw is None: continue
    stats['nets'] += 1
    for _ in range(NS):
        v = draw()
        if v is None: break
        x = randx(len(S))
        assert all(sum(N[a][b] * v[b] for b in range(len(v))) == 0 for a in range(len(S)))
        J = jac(N, Y, v, x)
        cl, P = strip(charpoly(J))
        rank = sp.Matrix(N).rank(); c = len(S) - rank
        if cl != c: continue      # fold (p0 = 0): skip
        stats['states'] += 1
        if has_imag_root(P): stats['skipped_imag'] += 1; continue
        nP = n_rhp(P)
        for i, X in enumerate(S):
            z, R = strip(charpoly(minor(J, i)))
            if z != c - 1: continue
            if has_imag_root(R): stats['skipped_imag'] += 1; continue
            nRr = n_rhp(R)
            f, w = decide(P, R)
            stats['pairs'] += 1
            dR = nRr - nP; sg = int(P[0] * R[0] < 0)
            key = 'c=%d nP=%d dR=%+d p0r0<0=%d fires=%s' % (c, nP, dR, sg, f)
            stats['by'][key] = stats['by'].get(key, 0) + 1
            if f: stats['fires'] += 1
            if not f and dR != sg:
                stats['viol'] += 1; viol.append(dict(S=S, rx=rx, x=[str(e) for e in x], v=[str(e) for e in v], X=X))
            if f and stats['q1_checked'] < 300 and rng.random() < 0.3:
                e = extended_check(S, N, Y, x, v, X, w, P, R)
                stats['q1_checked'] += 1; stats['q1_ok'] += int(e['q1']); stats['div_ok'] += int(e['div'])
stats['secs'] = round(time.time() - t0, 1)
print(json.dumps(stats, indent=0))
json.dump(dict(stats=stats, violations=viol[:20]), open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'tN_seed%d.json' % seed), 'w'), indent=1)
