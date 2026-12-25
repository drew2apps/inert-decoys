"""check `index-theorem` census recheck (study `index-theorem` item 7 and item 8): own network build from data/extraction.json (nu/alpha directly),
own exact decision / RHP counts / extended-system check; kappa = alpha/beta along the firing set (exact formula
evaluated at many rational w) and its w -> 0 limit |p0/r0|."""
import sys, os, json, math, statistics
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from checklib import *
V = json.load(open('../../data/verdicts.json')); E = json.load(open('../../data/extraction.json'))
MIDS = ['BIOMD0000000026', 'BIOMD0000000028', 'BIOMD0000000030', 'BIOMD0000000046', 'BIOMD0000000539', 'BIOMD0000000646',
        'BIOMD0000000870', 'BIOMD0000000871']
res = {}; tot = dict(saddles=0, pairs_fire=0, forced=0, good=0, extra=[], forced_not_fire=0)
kap = []
for mid in MIDS:
    d = E[mid]; S = d['species']; n = len(S); m = len(d['reactions'])
    N = [[0] * m for _ in S]; Y = [[0] * m for _ in S]
    for j, r in enumerate(d['reactions']):
        for i, a in r['alpha'].items(): Y[int(i)][j] = int(a)
        for i, nu in r['nu'].items(): N[int(i)][j] = Fr(nu); assert Fr(nu).denominator == 1; N[int(i)][j] = int(Fr(nu))
    w = V[mid]['structural']['witness']; k = [Fr(t) for t in w['k']]; assert len(k) == m
    for pt in ('x', 'x2'):
        x = [Fr(t) for t in w[pt]]
        v = [k[j] * math.prod([x[s] ** Y[s][j] for s in range(n)]) for j in range(m)]
        assert all(sum(N[a][b] * v[b] for b in range(m)) == 0 for a in range(n))
        J = jac(N, Y, v, x); cl, P = strip(charpoly(J))
        if cl == 0 or has_imag_root(P): continue
        nP = n_rhp(P)
        if nP == 0: continue
        tot['saddles'] += 1; row = {}
        for i, X in enumerate(S):
            z, R = strip(charpoly(minor(J, i)))
            if z != cl - 1: continue
            assert not has_imag_root(R)
            nR = n_rhp(R); forced = nR - nP not in (0, 1)
            f, wf = decide(P, R)
            r = dict(nR=nR, forced=forced, fires=f)
            if forced and not f: tot['forced_not_fire'] += 1
            if f:
                tot['pairs_fire'] += 1; tot['forced'] += int(forced)
                if not forced: tot['extra'].append('%s/%s/%s' % (mid, pt, X))
                e = extended_check(S, N, Y, x, v, X, wf, P, R)
                ok = e['div'] and e['q1'] and e['rest_nR'] == 0 and e['re_dl'] != 0
                tot['good'] += int(ok); r.update(div=e['div'], q1=e['q1'], rest_nR=e['rest_nR'], re_dl=float(e['re_dl']),
                                                 bound_ratio_at_witness=float(e['bound_ratio']))
                # kappa along w: float grid using exact phi at rationals
                ks = []
                for t in range(-90, 61):
                    ww = Fr(10) ** (t // 10) * Fr(10 + (t % 10) * 9, 10)  # ~ log grid
                    a, b = phi_parts(P, R, ww)
                    if a < 0 < b: ks.append((float(ww), float((a * a + b * b) / (-a))))
                lim0 = float(abs(P[0] / R[0])) if P[0] * R[0] < 0 else None
                kmin = min(ks, key=lambda t: t[1]) if ks else None
                mono = all(ks[i][1] <= ks[i + 1][1] * (1 + 1e-12) for i in range(len(ks) - 1)) if ks else None
                r.update(kappa_w0_limit=lim0, kappa_grid_min=kmin, kappa_nondecreasing_on_grid=mono)
                kap.append(('%s/%s/%s' % (mid, pt, X), lim0, kmin, mono))
            row[X] = r
        res['%s/%s' % (mid, pt)] = dict(nP=nP, per=row)
        print(mid, pt, 'nP', nP, 'conserved', len(row), 'fire', sum(r['fires'] for r in row.values()),
              'forced', sum(r['forced'] for r in row.values()), flush=True)
print(json.dumps(tot))
bf = []
for name, lim0, kmin, mono in kap:
    kinf = min([t for t in [lim0, kmin[1] if kmin else None] if t is not None])
    bf.append((kinf / (1 + kinf), name, lim0 is not None, mono))
bf.sort()
print('bound-fraction infimum: min %.4f (%s) max %.4f (%s) median %.4f' % (bf[0][0], bf[0][1], bf[-1][0], bf[-1][1], statistics.median([b[0] for b in bf])))
print('pairs with w->0 in firing set (p0 r0 < 0):', sum(b[2] for b in bf), '; kappa nondecreasing on grid:', sum(1 for b in bf if b[3]), 'of', len(bf))
print('non-monotone:', [b[1] for b in bf if not b[3]])
json.dump(dict(totals=tot, per=res, bound_fraction=bf), open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'census_recheck.json'), 'w'), indent=1, default=str)
