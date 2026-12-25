# Memory-bounded version of delta.py + region_sub.py (same statement, same certificate polynomial).
#
# Q_t = r + t*lam*D (degree 6). Steps:
#  1. Delta3, Delta4 of Q_t (unsubstituted): coefficient signs, nonzero t^0 and top-t parts.
#  2. Region r6 > 0 substitution hMpp = A/g, hMppF = Bf/C (as in region_sub.py), done on the coefficients:
#     each coefficient q_i of Q_t has degree <= 1 in hMpp and in hMppF (asserted), so q_i' = g*C*q_i(A/g, Bf/C)
#     is a polynomial, and Delta5(q') = (g*C)^5 * Delta5(q)(A/g, Bf/C) because Delta5 is homogeneous of degree 5
#     in (q0, ..., q6). (g*C)^5 = g^5 (g hMp tau)^5 is exactly the multiplier of region_sub.py.
#  3. Delta5(q') from its 13-term expansion in q0..q6 (q0 = 1 + t*D5, here 1 + t(a + u1) for DFC_R), one slice at a time: a slice is a fixed degree in
#     t and in each variable of SLICE (variables the substitution does not touch). Each slice's coefficient signs
#     are counted and the slice is evaluated at fixed random integer points; the sum over all slices is compared
#     with an independent exact evaluation (Fractions, Gaussian elimination of the 5x5 Hurwitz matrix).
# Usage: python3 -I pencil_sliced.py NET X [SLICEVARS comma list, default a]
import json, sys, time, random, itertools, resource
from fractions import Fraction as Fr
import sympy as sp, flint

net, Xn = sys.argv[1], sys.argv[2]
SLICE = (sys.argv[3].split(',') if len(sys.argv) > 3 else ['a'])
d = json.load(open(f'{net}_{Xn}.json'))          # written by build.py in this run
V = d['vars'] + ['t']
def mem(): return f'{resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1048576:.2f} GB'
def log(*a): print(*a, flush=True)

ctx = flint.fmpz_mpoly_ctx.get(V, 'lex')
def conv(s, c=ctx, names=V):
    e = sp.sympify(s)
    if e == 0: return c.from_dict({})
    return c.from_dict({tuple(int(x) for x in m): int(k) for m, k in sp.Poly(e, *sp.symbols(names)).as_dict().items()})
r = [conv(s) for s in d['r']]; D = [conv(s) for s in d['D']]
t = ctx.gens()[-1]; ZERO = ctx.from_dict({})
Dk = {5 - i: D[i + 1] for i in range(6)}
q = [r[i] + t * Dk.get(5 - i, ZERO) for i in range(7)]   # q[i] coefficient of lam^(6-i)

def negcount(P):
    n = 0
    for c in P.coeffs():
        if c < 0: n += 1
    return n
def tslice(P, var, k, c=None):
    # coefficient part of var^k, keeping var^k in the monomials
    c = c or P.context(); i = c.names().index(var); g = c.gens()[i]
    Q = P
    for _ in range(k): Q = Q.derivative(var)
    f = 1
    for j in range(2, k + 1): f *= j
    Q = Q.subs({var: 0})
    Q = Q / f if f > 1 else Q            # exact division (coefficients divisible by k!)
    return Q * g**k

qs = sp.symbols('q0:7')
def Hsym(k): return sp.Matrix(k, k, lambda i, j: qs[2*(j+1)-(i+1)] if 0 <= 2*(j+1)-(i+1) <= 6 else 0)
EXP = {k: sp.Poly(sp.expand(Hsym(k).det()), *qs).as_dict() for k in (3, 4, 5)}
def delta_full(qq, k):
    acc = None
    for m, c in EXP[k].items():
        term = qq[0] * 0 + int(c)
        for i, e in enumerate(m):
            for _ in range(e): term = term * qq[i]
        acc = term if acc is None else acc + term
    return acc

import os
SHARD = os.environ.get('SHARD', '0/1'); SI, SN = map(int, SHARD.split('/'))
STEP1 = os.environ.get('STEP1', '1') == '1'
STEP3 = os.environ.get('STEP3', '1') == '1'
# ---- step 1: Delta3, Delta4 unsubstituted
for k in ((3, 4) if STEP1 else ()):
    t0 = time.time(); P = delta_full(q, k)
    td = P.degrees()[V.index('t')]
    P0 = P.subs({'t': 0}); Ptop = tslice(P, 't', td)
    log(net, Xn, f'Delta{k}: t-degree 0..{td}; t^0 part terms', len(P0), f'; t^{td} part terms', len(Ptop))
    log(net, Xn, f'Delta{k}: terms', len(P), 'negative', negcount(P), 'time', round(time.time() - t0, 1), 's', 'peak', mem())
    del P, P0, Ptop

# ---- step 2: substitution on the coefficients
rest = [v for v in d['vars'] if v not in ('hMpp', 'hMppF')]
W = rest + ['tau', 'z', 't']
cw = flint.fmpz_mpoly_ctx.get(W, 'lex')
G = {w: cw.gens()[i] for i, w in enumerate(W)}
hM, hMp, hE, hF, tau, z = G['hM'], G['hMp'], G['hE'], G['hF'], G['tau'], G['z']
g = hE + hM
A = hE * hM + tau
Kg = hE*hF*hM*hMp*g + A*(hE*hF*hM + hE*hF*hMp + hE*hM*hMp + hF*hM*hMp)
Bf = Kg + z; C = g * hMp * tau
def to_w(P):
    # P in ctx with hMpp, hMppF set to 0 already: map variables by name into cw
    return P.compose(*[G[v] if v in G else cw.from_dict({}) for v in V], ctx=cw)
qp = [None] * 7
for i in range(7):
    P = q[i]
    dg = P.degrees(); assert dg[V.index('hMpp')] <= 1 and dg[V.index('hMppF')] <= 1, ('degree', i)
    P00 = P.subs({'hMpp': 0, 'hMppF': 0})
    P10 = P.derivative('hMpp').subs({'hMpp': 0, 'hMppF': 0})
    P01 = P.derivative('hMppF').subs({'hMpp': 0, 'hMppF': 0})
    P11 = P.derivative('hMpp').derivative('hMppF')
    qp[i] = g*C*to_w(P00) + C*A*to_w(P10) + g*Bf*to_w(P01) + A*Bf*to_w(P11)
log('substituted coefficients q\' terms', [len(x) for x in qp], 'peak', mem())

# ---- step 3: Delta5(q') slice by slice
SV = ['t'] + SLICE
def split(P):
    # dict: degree tuple over SV -> slice (as polynomial keeping the monomials)
    res = {(): P}
    for v in SV:
        new = {}
        for key, Q in res.items():
            dv = Q.degrees()[W.index(v)]
            for k in range(dv + 1):
                S = tslice(Q, v, k)
                if not S.is_zero(): new[key + (k,)] = S
        res = new
    return res
qsl = [split(x) for x in qp]
# targets: all degree tuples reachable by some monomial of the expansion
def add_keys(K1, K2): return tuple(x + y for x, y in zip(K1, K2))
targets = set()
for m in EXP[5]:
    combos = [tuple([0] * len(SV))]
    for i, e in enumerate(m):
        for _ in range(e):
            combos = {add_keys(c, k) for c in combos for k in qsl[i]}
    targets |= set(combos)
targets = sorted(targets)
if not STEP3: targets = []
mine = set(targets[(len(targets) * SI) // SN:(len(targets) * (SI + 1)) // SN]) if os.environ.get('CONTIG', '1') == '1' else set(targets[SI::SN])
import re, ast
DONE = set()
if os.environ.get('RESUME'):
    for fn in os.environ['RESUME'].split(','):
        if not os.path.exists(fn): continue
        for line in open(fn):
            mm = re.match(r'slice (\{.*?\}):', line)
            if mm and 'vals' in line:
                dd = ast.literal_eval(mm.group(1)); DONE.add(tuple(dd[v] for v in SV))
    log('resuming; already done:', len(DONE))
log('Delta5 slices to compute:', len(targets), 'over', SV)

random.seed(20261219)
PTS = [{w: random.randint(1, 9) for w in W} for _ in range(3)]
def ev(P, pt): return int(P(*[pt[w] for w in W]))
acc_val = [0] * len(PTS)
# Memoised partial products: PP[(prefix factor indices, key)] = slice of the product of those factors with
# SV-degree == key. Least-recently-used entries are dropped above CACHE_GB; every value is recomputed exactly on a miss.
import collections
CACHE_GB = float(os.environ.get('CACHE_GB', '2'))
PP = collections.OrderedDict(); PPbytes = [0]
ONE = cw.from_dict({tuple([0] * len(W)): 1})
def _size(P): return 48 * len(P) + 64
def pprod(idx, key):
    # idx: tuple of factor indices (into qsl), product of qsl[i] over idx, slice at key (None if empty)
    if len(idx) == 0: return ONE if all(k == 0 for k in key) else None
    if len(idx) == 1: return qsl[idx[0]].get(key)
    ck = (idx, key)
    if ck in PP: PP.move_to_end(ck); return PP[ck]
    last = idx[-1]; acc = None
    for k2, P2 in qsl[last].items():
        k1 = tuple(a - b for a, b in zip(key, k2))
        if min(k1) < 0: continue
        P1 = pprod(idx[:-1], k1)
        if P1 is None: continue
        pr = P1 * P2; acc = pr if acc is None else acc + pr
    if acc is not None and acc.is_zero(): acc = None
    if len(idx) <= 4:
        PP[ck] = acc; PPbytes[0] += _size(acc) if acc is not None else 64
        while PPbytes[0] > CACHE_GB * 2**30 and PP:
            _, v = PP.popitem(last=False); PPbytes[0] -= _size(v) if v is not None else 64
    return acc
def slice_of_product(factors_idx, target):
    # factors_idx sorted so that the largest factor is last; the last product is not cached
    return pprod(tuple(factors_idx), target) if len(factors_idx) <= 4 else _final(tuple(factors_idx), target)
def _final(idx, key):
    last = idx[-1]; acc = None
    for k2, P2 in qsl[last].items():
        k1 = tuple(a - b for a, b in zip(key, k2))
        if min(k1) < 0: continue
        P1 = pprod(idx[:-1], k1)
        if P1 is None: continue
        pr = P1 * P2; acc = pr if acc is None else acc + pr
    return acc
GROUP = os.environ.get('GROUP', '0') == '1'
GROUPS = {}
for m, c in EXP[5].items():
    facs = []
    for i, e in enumerate(m): facs += [i] * e
    facs.sort(key=lambda i: len(qp[i]))
    GROUPS.setdefault(facs[-1], []).append((tuple(facs[:-1]), int(c)))
CS = collections.OrderedDict(); CSbytes = [0]
def cslice(i, key):
    ck = (i, key)
    if ck in CS: CS.move_to_end(ck); return CS[ck]
    acc = None
    for idx, c in GROUPS[i]:
        P = pprod(idx, key)
        if P is None: continue
        P = P * c; acc = P if acc is None else acc + P
    if acc is not None and acc.is_zero(): acc = None
    CS[ck] = acc; CSbytes[0] += _size(acc) if acc is not None else 64
    while CSbytes[0] > float(os.environ.get('CCACHE_GB', '1')) * 2**30 and CS:
        _, v = CS.popitem(last=False); CSbytes[0] -= _size(v) if v is not None else 64
    return acc
tot = 0; totneg = 0; byt = {}
CLAIMDIR = os.environ.get('CLAIMDIR')
order = targets
if CLAIMDIR:
    os.makedirs(CLAIMDIR, exist_ok=True)
    st = (len(targets) * SI) // SN; order = targets[st:] + targets[:st]; mine = set(targets)
def _avail_gb():
    for line in open('/proc/meminfo'):
        if line.startswith('MemAvailable:'): return int(line.split()[1]) / 2**20
    return 1e9
MEMGATE = float(os.environ.get('MEMGATE_GB', '0'))
def claim(T):
    while MEMGATE and _avail_gb() < MEMGATE: time.sleep(20)   # wait for memory before starting a slice
    if not CLAIMDIR: return True
    try:
        fd = os.open(os.path.join(CLAIMDIR, '_'.join(map(str, T))), os.O_CREAT | os.O_EXCL | os.O_WRONLY); os.close(fd); return True
    except FileExistsError:
        return False
for T in order:
    if T not in mine or T in DONE: continue
    if not claim(T): continue
    t0 = time.time(); S = None
    if GROUP:
        # Delta5 = sum_i q_i * C_i, C_i = sum of the monomials whose largest factor is q_i, divided by q_i;
        # C_i's slices are formed (and cancel) before the last multiplication.
        for i, Ci in GROUPS.items():
            for k2, P2 in qsl[i].items():
                k1 = tuple(a - b for a, b in zip(T, k2))
                if min(k1) < 0: continue
                C = cslice(i, k1)
                if C is None: continue
                pr = C * P2; S = pr if S is None else S + pr
    else:
      for m, c in EXP[5].items():
        facs = []
        for i, e in enumerate(m): facs += [i] * e
        facs.sort(key=lambda i: len(qp[i]))
        P = slice_of_product(facs, T)
        if P is None: continue
        P = P * int(c)
        S = P if S is None else S + P
    if S is None or S.is_zero():
        continue
    n = len(S); ng = negcount(S); tot += n; totneg += ng
    byt.setdefault(T[0], [0, 0]); byt[T[0]][0] += n; byt[T[0]][1] += ng
    vals = [ev(S, pt) for pt in PTS]
    for j in range(len(PTS)): acc_val[j] += vals[j]
    log(f'slice {dict(zip(SV, T))}: terms {n} negative {ng} ({round(time.time()-t0,1)} s, peak {mem()}, cache {PPbytes[0]/2**30:.2f} GB) vals {vals}')
    if ng: json.dump({'vars': W, 'slice': T, 'poly': S.str()}, open(f'{net}_{Xn}_neg_{"_".join(map(str,T))}.json', 'w'))
    del S
for k in sorted(byt): log(f't^{k}: terms {byt[k][0]} negative {byt[k][1]}')
log('TOTAL terms', tot, 'negative', totneg)

# independent exact evaluation at the same points
def det_frac(M):
    M = [row[:] for row in M]; n = len(M); dt = Fr(1)
    for c in range(n):
        p = next((r_ for r_ in range(c, n) if M[r_][c] != 0), None)
        if p is None: return Fr(0)
        if p != c: M[c], M[p] = M[p], M[c]; dt = -dt
        dt *= M[c][c]
        for r_ in range(c + 1, n):
            f = M[r_][c] / M[c][c]
            for cc in range(c, n): M[r_][cc] -= f * M[c][cc]
    return dt
syms = sp.symbols(V)
qexpr = [sp.sympify(s) for s in d['r']]
Dexpr = [sp.sympify(s) for s in d['D']]
for j, pt in enumerate(PTS):
    gv = pt['hE'] + pt['hM']; hMppv = Fr(pt['hE'] * pt['hM'] + pt['tau'], gv)
    Kv = (pt['hE']*pt['hF']*pt['hM']*pt['hMp'] + hMppv*(pt['hE']*pt['hF']*pt['hM'] + pt['hE']*pt['hF']*pt['hMp'] + pt['hE']*pt['hM']*pt['hMp'] + pt['hF']*pt['hM']*pt['hMp']))
    hMppFv = (gv * Kv + pt['z']) / (gv * pt['hMp'] * pt['tau'])
    full = {**{w: Fr(pt[w]) for w in rest}, 'hMpp': hMppv, 'hMppF': hMppFv, 't': Fr(pt['t'])}
    sub = {sp.Symbol(k): sp.Rational(v.numerator, v.denominator) for k, v in full.items()}
    def R(e):
        x = sp.Rational(e.subs(sub)); return Fr(int(x.p), int(x.q))
    rv = [R(e) for e in qexpr]
    Dv = [R(e) for e in Dexpr]
    qv = [rv[i] + full['t'] * (Dv[i + 1] if i + 1 <= 6 else 0) for i in range(7)]
    H5 = [[qv[2*(jj+1)-(ii+1)] if 0 <= 2*(jj+1)-(ii+1) <= 6 else Fr(0) for jj in range(5)] for ii in range(5)]
    direct = det_frac(H5) * (gv * gv * pt['hMp'] * pt['tau']) ** 5
    if SN == 1: log(f'point {j}:', 'match' if direct == acc_val[j] else f'MISMATCH {direct} vs {acc_val[j]}')
    else: log(f'POINT {j} shard {SI}/{SN} partial {acc_val[j]} direct {direct}')
log('peak', mem())
