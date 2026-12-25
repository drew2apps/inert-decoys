# Combine check: every target present once; sum over slices of G^alpha * P_alpha(pt) equals Delta5 evaluated
# directly (Fractions, Hurwitz 5x5 by elimination, from r and D in the original coordinates) at random points.
import sys, os, json, random
from fractions import Fraction as Fr
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = sys.argv[1]; meta = json.load(open(os.path.join(OUT, 'meta.json'))); NET, CH, H, G = meta['NET'], meta['CH'], meta['H'], meta['G']
vals = {}; bad = 0; n = 0
for fn in os.listdir(OUT):
    if fn.startswith('verify_') and fn.endswith('.json'):
        st = json.load(open(os.path.join(OUT, fn))); bad += len(st['bad']); n += st['ok']
        for f, (k, vv) in st['vals'].items():
            assert tuple(k) not in vals; vals[tuple(k)] = [Fr(v) for v in vv]
d = json.load(open(os.path.join(HERE, f'{NET}_M.json'))); V0 = d['vars']; S0 = {x: sp.Symbol(x) for x in V0}
rE = [sp.sympify(s) for s in d['r']]; DE = [sp.sympify(s) for s in d['D']]
fr = [sp.lambdify(list(S0.values()), e) for e in rE]; fd = [sp.lambdify(list(S0.values()), e) for e in DE]
def detf(M):
    M = [row[:] for row in M]; k = len(M); dt = Fr(1)
    for c in range(k):
        p = next((i for i in range(c, k) if M[i][c] != 0), None)
        if p is None: return Fr(0)
        if p != c: M[c], M[p] = M[p], M[c]; dt = -dt
        dt *= M[c][c]
        for i in range(c + 1, k):
            f = M[i][c] / M[c][c]
            for j in range(c, k): M[i][j] -= f * M[c][j]
    return dt
rng = random.Random(7); ok = True
for j, pt in enumerate(meta['points']):
    for trial in range(2):
        gv = {x: Fr(rng.randint(1, 30), rng.randint(1, 7)) for x in G}
        hv = dict(zip(H, [Fr(v) for v in pt]))
        orig = {}
        for x in V0:
            if x in hv: orig[x] = hv[x]
            elif x in gv: orig[x] = gv[x]
        if CH == 'T': orig['hMpp'] = hv['hE'] + hv['tau']
        else: orig['hE'] = hv['hMpp'] + hv['sig']
        args = [orig[x] for x in V0]; t = gv['t']
        qv = [Fr(fr[i](*args)) + t * (Fr(fd[i + 1](*args)) if i + 1 <= 6 else 0) for i in range(7)]
        H5 = [[qv[2*(jj+1)-(ii+1)] if 0 <= 2*(jj+1)-(ii+1) <= 6 else Fr(0) for jj in range(5)] for ii in range(5)]
        direct = detf(H5)
        s = Fr(0)
        for k, vv in vals.items():
            w = Fr(1)
            for x, e in zip(G, k): w *= gv[x] ** e
            s += w * vv[j]
        print('point', j, trial, 'sum of slices == direct:', s == direct); ok &= (s == direct)
print(NET, CH, 'slices verified', n, 'of targets', meta['targets'], 'distinct keys', len(vals), 'bad', bad, 'combine', 'PASS' if ok and bad == 0 and len(vals) == meta['targets'] else 'FAIL')
