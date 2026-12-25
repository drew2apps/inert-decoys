"""Theorem D beyond NINE (study `sign-lemmas-and-witnesses`). For a mass-action network, sample positive steady states in convex parameters
(random rational x > 0, random rational flux v > 0 in ker N; rate constants k = v / x^Y), and for every saddle
(reduced determinant p0 < 0) and every species X with r_X losing exactly one zero root (X in the support of a
conservation law) record p0 r0 < 0 and W = p1 r0 - p0 r1 > 0 (Theorem D + Q4 -> decoy double zero + low-frequency
imaginary pairs). For one firing case per network, an exact Hopf witness at a small rational w: the full extended
Jacobian is built from the reactions, its char poly is divided by (l^2 + w^2), the rest is checked Hurwitz-stable,
and the char poly is compared with the Q1 formula.
Usage: python3 -I thmD.py NAME nsamples seed"""
import json, sys, os, random, math, itertools
from fractions import Fraction as Fr
import numpy as np
import flint, sympy as sp
from scipy.optimize import linprog
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', 'decoy-criterion'))
import qlib

def nsite(n):
    sp_ = ['M%d' % i for i in range(n + 1)] + ['E', 'F'] + ['M%dE' % i for i in range(n)] + ['M%dF' % (i + 1) for i in range(n)]
    rx = []
    for i in range(n):
        rx += [('M%d+E' % i, 'M%dE' % i), ('M%dE' % i, 'M%d+E' % (i + 1)), ('M%d+F' % (i + 1), 'M%dF' % (i + 1)), ('M%dF' % (i + 1), 'M%d+F' % i)]
    return sp_, rx

def from_extraction(mid):
    d = json.load(open(os.path.join(HERE, '..', '..', '..', 'data', 'extraction.json')))[mid]
    S = d['species']; rx = []
    for r in d['reactions']:
        reac = '+'.join(sum([[S[int(i)]] * int(e) for i, e in r['alpha'].items()], [])) or '0'
        prod = {int(i): Fr(v) for i, v in r['nu'].items()}
        for i, e in r['alpha'].items(): prod[int(i)] = prod.get(int(i), 0) + int(e)
        assert all(v >= 0 and v.denominator == 1 for v in prod.values())
        pr = '+'.join(sum([[S[i]] * int(v) for i, v in sorted(prod.items()) if v > 0], [])) or '0'
        rx.append((reac, pr))
    return S, rx

def mats(S, rx):
    ix = {s: i for i, s in enumerate(S)}
    N = [[0] * len(rx) for _ in S]; Y = [[0] * len(rx) for _ in S]
    for j, (a, b) in enumerate(rx):
        if a != '0':
            for s in a.split('+'): N[ix[s]][j] -= 1; Y[ix[s]][j] += 1
        if b != '0':
            for s in b.split('+'): N[ix[s]][j] += 1
    return N, Y

def flux_sampler(N, rng):
    nr = len(N[0])
    K = sp.Matrix(N).nullspace()
    K = [[Fr(int(sp.fraction(e)[0]), int(sp.fraction(e)[1])) for e in col] for col in K]
    A_eq = np.array(N, float); b_eq = np.zeros(len(N))
    verts = []
    for _ in range(3 * nr):
        c = rng.standard_normal(nr)
        res = linprog(c, A_eq=np.vstack([A_eq, np.ones(nr)]), b_eq=np.append(b_eq, 1), bounds=[(0, None)] * nr, method='highs')
        if res.status == 0: verts.append(res.x)
    V = np.array(verts)
    assert (V.sum(0) > 1e-12).all(), 'some reaction has zero flux in every steady state'
    Km = np.array([[float(e) for e in col] for col in K]).T          # nr x d
    def draw():
        for _ in range(200):
            wts = rng.dirichlet(np.ones(len(V)) * 0.5)
            v = wts @ V
            c, *_ = np.linalg.lstsq(Km, v, rcond=None)
            c = c * np.exp(0.2 * rng.standard_normal(len(c)))
            cq = [Fr(x).limit_denominator(64) for x in c]
            vq = [sum(cq[j] * K[j][r] for j in range(len(K))) for r in range(nr)]
            if all(e > 0 for e in vq): return vq
        return None
    return draw

def red(p):
    z = next(i for i, a in enumerate(p) if a != 0); return z, p[z:]

def run(name, S, rx, nsamp, seed):
    rng = np.random.default_rng(seed); random.seed(seed)
    N, Y = mats(S, rx); draw = flux_sampler(N, rng)
    stats = {'samples': 0, 'saddles': 0, 'saddle_fires_some_X': 0, 'pairs_saddle': 0, 'pairs_fire': 0,
             'pairs_saddle_r0pos': 0, 'pairs_saddle_r0pos_Wneg': 0, 'stable_or_nonsaddle_pairs_W_route': 0}
    per_X = {}; witness = None
    for it in range(nsamp):
        v = draw()
        if v is None: continue
        x = [Fr(2) ** random.randint(-3, 3) * Fr(random.randint(1, 9), random.randint(1, 9)) for _ in S]
        J = qlib.jac(N, Y, v, x)
        p = qlib.charpoly(J); cz, pr = red(p)
        stats['samples'] += 1
        if not pr[0] < 0: continue
        stats['saddles'] += 1; fired = False
        for i, X in enumerate(S):
            r = qlib.charpoly(qlib.minor(J, i)); rz, rr = red(r)
            if rz != cz - 1: continue
            stats['pairs_saddle'] += 1
            p0, p1, r0, r1 = pr[0], pr[1], rr[0], rr[1]
            W = p1 * r0 - p0 * r1
            d = per_X.setdefault(X, [0, 0, 0])
            d[0] += 1
            if r0 > 0:
                stats['pairs_saddle_r0pos'] += 1; d[1] += 1
                if W > 0:
                    stats['pairs_fire'] += 1; d[2] += 1; fired = True
                    if witness is None:
                        witness = exact_witness(S, rx, N, Y, v, x, J, p, r, X)
                else:
                    stats['pairs_saddle_r0pos_Wneg'] += 1
        stats['saddle_fires_some_X'] += fired
    return dict(name=name, stats=stats, per_X=per_X, witness=witness)

def _ceval(co_low, w):
    """exact value (re, im) of a low->high rational polynomial at l = i w."""
    re = im = Fr(0); pr, pi = Fr(1), Fr(0)
    for c in co_low:
        re += c * pr; im += c * pi; pr, pi = -pi * w, pr * w
    return re, im

def transversality(p, r, alpha, beta, w):
    """Re d(lambda)/d(alpha) at lambda = i w for F = (l + beta) p + alpha l r (beta fixed).
    d(lambda)/d(alpha) = -F_alpha(i w) / F'(i w); returns (Re, simple) exactly."""
    F = qlib.q1_poly(p, r, alpha, beta)
    Fa = [a - b for a, b in zip(qlib.q1_poly(p, r, Fr(1), beta), qlib.q1_poly(p, r, Fr(0), beta))]
    dF = [k * F[k] for k in range(1, len(F))]
    ar, ai = _ceval(Fa, w); br, bi = _ceval(dF, w); den = br * br + bi * bi
    if den == 0: return None, False
    return -(ar * br + ai * bi) / den, True

def exact_witness(S, rx, N, Y, v, x, J, p, r, X):
    for e in range(2, 9):
        w = Fr(1, 10 ** e) if e < 8 else Fr(1, 10 ** 8)
        re, im = qlib.phi(p, r, w)
        if re < 0 and im > 0: break
    else:
        return dict(ok=False, why='no small w in quadrant')
    beta = w * (-re) / im; alpha = im * (beta * beta + w * w) / w
    i = S.index(X); kon, koff = beta / (2 * x[i]), beta / 2; z = alpha / kon; xz = kon * x[i] * z / koff
    S2 = S + ['Zd', X + '_Zd']; rx2 = list(rx) + [(X + '+Zd', X + '_Zd'), (X + '_Zd', X + '+Zd')]
    N2, Y2 = mats(S2, rx2)
    v2 = list(v) + [kon * x[i] * z, koff * xz]; x2 = list(x) + [z, xz]
    assert all(sum(N2[a][b] * v2[b] for b in range(len(rx2))) == 0 for a in range(len(S2)))
    J2 = qlib.jac(N2, Y2, v2, x2)
    chi = qlib.charpoly(J2)
    q1 = chi == [Fr(0)] + qlib.q1_poly(p, r, alpha, beta)
    m = next(a for a, c in enumerate(chi) if c != 0)
    g, rem = qlib.polydiv(chi[m:], [w * w, Fr(0), Fr(1)])
    div = all(e == 0 for e in rem)
    hur = all(h > 0 for h in qlib.hurwitz_minors(g)) and all(c > 0 for c in g)
    k = [v[j] / math.prod([x[s] ** Y[s][j] for s in range(len(S))]) for j in range(len(rx))]
    tre, simple = transversality(p, r, alpha, beta, w)
    trans = simple and tre is not None and tre != 0
    return dict(ok=bool(q1 and div and hur and trans), X=X, omega=str(w), q1_exact=q1, divisible=div, rest_hurwitz=hur,
                transversal=trans, re_dlam_dalpha=str(tre),
                alpha=str(alpha), beta=str(beta), x=[str(e) for e in x], v=[str(e) for e in v], k=[str(e) for e in k])

if __name__ == '__main__':
    name, ns, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    if name.startswith('nsite'): S, rx = nsite(int(name[5:]))
    elif name == 'NINE': S, rx = qlib.NETS['NINE'][0], qlib.NETS['NINE'][1]
    else: S, rx = from_extraction(name)
    out = run(name, S, rx, ns, seed)
    json.dump(out, open(os.path.join(HERE, 'thmD_%s.json' % name), 'w'), indent=1)
    print(name, json.dumps(out['stats']), json.dumps(out['per_X']))
    w = out['witness']
    print(' witness:', None if w is None else {k_: w[k_] for k_ in ('ok', 'X', 'omega', 'q1_exact', 'divisible', 'rest_hurwitz', 'transversal', 're_dlam_dalpha')} if 'X' in w else w)
