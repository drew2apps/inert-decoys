# Independent verifier for worker.py checkpoints (second implementation).
#  * rebuilds q_i = r_i + t*D_(i+1) in the chart with flint compose (no sympy substitution), splits by G-degree;
#  * recomputes each slice P_alpha by a truncated Laplace expansion of the 5x5 Hurwitz matrix (column prefixes);
#  * checks sha256(P_alpha) against the checkpoint, then  L*P - s1*g >= 0  coefficientwise in exact Fractions
#    (plain dict arithmetic, not flint), L, s1 >= 0, L*P != 0;
#  * records for the combine check and the boundary/strictness checks.
# usage: [SHARD=i/N] python3 -I verify2.py OUTDIR       -> OUTDIR/verify_i_N.json
import sys, os, json, gzip, hashlib, time
from fractions import Fraction as Fr
import sympy as sp, flint
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = sys.argv[1]; meta = json.load(open(os.path.join(OUT, 'meta.json')))
NET, CH, H, G = meta['NET'], meta['CH'], meta['H'], meta['G']
SI, SN = map(int, os.environ.get('SHARD', '0/1').split('/'))
d = json.load(open(os.path.join(HERE, f'{NET}_M.json'))); V0 = d['vars']
BIG = V0 + ['tau' if CH == 'T' else 'sig', 't']; cb = flint.fmpz_mpoly_ctx.get(BIG, 'lex'); gen = dict(zip(BIG, cb.gens()))
SB = sp.symbols(BIG)
def conv(s):
    e = sp.expand(sp.sympify(s))
    return cb.from_dict({}) if e == 0 else cb.from_dict({tuple(int(x) for x in m): int(c) for m, c in sp.Poly(e, *SB).as_dict().items()})
r = [conv(s) for s in d['r']]; D = [conv(s) for s in d['D']]
q = [r[i] + gen['t'] * D[i + 1] if i + 1 <= 6 else r[i] for i in range(7)]
img = [gen[n] for n in BIG]
if CH == 'T': img[BIG.index('hMpp')] = gen['hE'] + gen['tau']
else: img[BIG.index('hE')] = gen['hMpp'] + gen['sig']
q = [x.compose(*img) for x in q]
# gate: D6 / (its factors free of h-variables), via flint factor
c, facs = D[6].factor(); pre = cb.from_dict({tuple([0] * len(BIG)): int(c)})
for f, m in facs:
    if not any(f.degrees()[BIG.index(h)] > 0 for h in BIG if h.startswith('h')): pre = pre * f ** m
D6s, rem = divmod(D[6], pre); assert rem.is_zero(); gpoly = D6s.compose(*img)
iH = [BIG.index(n) for n in H]; iG = [BIG.index(n) for n in G]
assert all(gpoly.degrees()[i] == 0 for i in iG)
gd = {}
for m, cc in zip(gpoly.monoms(), gpoly.coeffs()): gd[tuple(int(m[i]) for i in iH)] = int(cc)
gmeta = {tuple(k): v for k, v in meta['g']}
assert gd == gmeta, 'gate differs from worker'
cH = flint.fmpz_mpoly_ctx.get(H, 'lex')
def split(p):
    out = {}
    for m, cc in zip(p.monoms(), p.coeffs()):
        out.setdefault(tuple(int(m[i]) for i in iG), {})[tuple(int(m[i]) for i in iH)] = int(cc)
    return {k: cH.from_dict(v) for k, v in out.items()}
qs = [split(x) for x in q]
def Hent(i, j):
    k = 2 * (j + 1) - (i + 1); return qs[k] if 0 <= k <= 6 else {}
def le(a, b): return all(x <= y for x, y in zip(a, b))
def smul(A, B, T):
    out = {}
    for k1, p1 in A.items():
        for k2, p2 in B.items():
            k = tuple(x + y for x, y in zip(k1, k2))
            if le(k, T): out[k] = out[k] + p1 * p2 if k in out else p1 * p2
    return out
def sadd(A, B, s):
    out = dict(A)
    for k, p in B.items(): out[k] = out[k] + s * p if k in out else s * p
    return out
nGk = len(G)
def colbounds():
    lo, hi = [], []
    for j in range(5):
        ks = [k for i in range(5) for k in Hent(i, j)]
        lo.append(tuple(min(k[c] for k in ks) for c in range(nGk))); hi.append(tuple(max(k[c] for k in ks) for c in range(nGk)))
    return lo, hi
CLO, CHI = colbounds()
def det_slice(T):
    Tt = tuple(T); memo = {}
    plo = [tuple(sum(CLO[j][c] for j in range(col)) for c in range(nGk)) for col in range(6)]
    phi = [tuple(sum(CHI[j][c] for j in range(col)) for c in range(nGk)) for col in range(6)]
    def keep(k, col):   # columns 0..col-1 still to come must be able to supply T - k
        return all(plo[col][c] <= Tt[c] - k[c] <= phi[col][c] for c in range(nGk))
    def minor(rows, col):       # det of rows x columns col..4 (only keys that can still reach T)
        if col == 5: return {tuple([0] * nGk): cH.from_dict({tuple([0] * len(H)): 1})}
        if rows in memo: return memo[rows]
        acc = {}
        for pos, i in enumerate(rows):
            e = Hent(i, col)
            if not e: continue
            sub = minor(rows[:pos] + rows[pos + 1:], col + 1)
            prod = {}
            for k1, p1 in e.items():
                for k2, p2 in sub.items():
                    k = tuple(x + y for x, y in zip(k1, k2))
                    if keep(k, col): prod[k] = prod[k] + p1 * p2 if k in prod else p1 * p2
            acc = sadd(acc, prod, -1 if pos % 2 else 1)
        memo[rows] = acc; return acc
    res = minor((0, 1, 2, 3, 4), 0).get(Tt)
    return None if res is None or res.is_zero() else res
# --- independent P1b chart image for 'chart P1b' records (route: hME first, then hMppF; same polynomial as chartfb)
RV = ['hMp', 'hE', 'hF', 'hMpE', 'hMpF', 'tau', 'rho', 'z']
if CH == 'T':
    import random as _r
    cR2 = flint.fmpz_mpoly_ctx.get(RV, 'lex'); GR = dict(zip(RV, cR2.gens()))
    AV = ['hMp', 'hE', 'hF', 'hMpE', 'hMppF', 'hMpF', 'tau', 'z']; cA = flint.fmpz_mpoly_ctx.get(AV, 'lex'); GA = dict(zip(AV, cA.gens()))
    def toA(dct, drop):   # dict over H (drop variable must have exponent 0)
        out = {}
        for m, c in dct.items():
            assert m[H.index(drop)] == 0
            e = [0] * len(AV)
            for v, k in zip(H, m):
                if v != drop: e[AV.index(v)] = k
            out[tuple(e)] = out.get(tuple(e), 0) + c
        return cA.from_dict(out)
    iEv = H.index('hME')
    c1d = {}; c0d = {}
    for m, c in gd.items():
        if m[iEv] == 1: mm = list(m); mm[iEv] = 0; c1d[tuple(mm)] = c
        else: c0d[m] = c
    C1, C0 = toA(c1d, 'hME'), toA(c0d, 'hME')
    hMp_, hE_, hF_, tau_, rho_ = GR['hMp'], GR['hE'], GR['hF'], GR['tau'], GR['rho']
    n1_ = hE_ * hF_ * hMp_ + hE_ * hF_ * (hE_ + tau_) + hE_ * hMp_ * (hE_ + tau_) + hF_ * hMp_ * (hE_ + tau_)
    d1_ = hMp_ * tau_ * (1 + rho_)
    FBPTS2 = [[_r.Random(99 + j).randint(1, 9) for _ in RV] for j in range(2)]
    def chart_image(Pd):
        dE = max(m[iEv] for m in Pd); dF = max(m[H.index('hMppF')] for m in Pd)
        parts = {}
        for m, c in Pd.items():
            mm = list(m); j = mm[iEv]; mm[iEv] = 0; parts.setdefault(j, {})[tuple(mm)] = c
        Zm = GA['z'] - C0; Q = cA.from_dict({})
        for j, dct in parts.items(): Q += toA(dct, 'hME') * Zm ** j * C1 ** (dE - j)
        Dt = dF + dE; iX = AV.index('hMppF')
        assert Q.degrees()[iX] <= Dt
        AH = ['hMp', 'hE', 'hF', 'hMpE', 'X', 'W1', 'hMpF', 'tau', 'z']; cAH = flint.fmpz_mpoly_ctx.get(AH, 'lex')
        dct = {}
        for m, c in zip(Q.monoms(), Q.coeffs()):
            m = [int(x) for x in m]; k = m[iX]
            dct[tuple(m[:4] + [k, Dt - k] + m[5:])] = int(c)
        out = cAH.from_dict(dct).compose(GR['hMp'], GR['hE'], GR['hF'], GR['hMpE'], n1_, d1_, GR['hMpF'], GR['tau'], GR['z'], ctx=cR2)
        return out, dE, dF

if CH == 'S':
    import random as _r
    RVS = ['hMp', 'hMpp', 'hF', 'hMpE', 'hMppF', 'hMpF', 'sig', 'z']
    cRS2 = flint.fmpz_mpoly_ctx.get(RVS, 'lex'); GRS = dict(zip(RVS, cRS2.gens()))
    iEv = H.index('hME')
    def toRS(dct):
        out = {}
        for m, c in dct.items():
            e = [0] * len(RVS)
            for v, k in zip(H, m):
                if v != 'hME': e[RVS.index(v)] = k
            out[tuple(e)] = out.get(tuple(e), 0) + c
        return cRS2.from_dict(out)
    c1d = {}; c0d = {}
    for m, c in gd.items():
        mm = list(m); j = mm[iEv]; mm[iEv] = 0
        (c1d if j == 1 else c0d)[tuple(mm)] = c
    C1S, C0S = toRS(c1d), toRS(c0d)
    FBPTS2 = [[_r.Random(99 + j).randint(1, 9) for _ in range(8)] for j in range(2)]
    def chart_image_S(Pd):
        dE = max(m[iEv] for m in Pd); parts = {}
        for m, c in Pd.items():
            mm = list(m); j = mm[iEv]; mm[iEv] = 0; parts.setdefault(j, {})[tuple(mm)] = c
        Zm = GRS['z'] - C0S; out = cRS2.from_dict({})
        for j, dct in parts.items(): out += toRS(dct) * Zm ** j * C1S ** (dE - j)
        return out
files = sorted(f for f in os.listdir(OUT) if f.endswith('.json.gz'))[SI::SN]
stats = dict(files=len(files), ok=0, bad=[], terms=0, s0_terms=0, how={}, vals={}, t0_nonzero_bnd=0)
PTS = meta['points']; ib = H.index('sig') if 'sig' in H else None
t0 = time.time()
for fn in files:
    rec = json.load(gzip.open(os.path.join(OUT, fn), 'rt')); T = tuple(rec['key'])
    P = det_slice(T)
    if P is None:
        if rec['terms'] != 0: stats['bad'].append([fn, 'slice zero here']); continue
        stats['ok'] += 1; stats['vals'][fn] = [rec['key'], ['0'] * len(PTS)]; continue
    Pd = {tuple(int(x) for x in m): int(cc) for m, cc in zip(P.monoms(), P.coeffs())}
    hsh = hashlib.sha256(json.dumps(sorted([list(m) + [cc] for m, cc in Pd.items()])).encode()).hexdigest()
    if hsh != rec['sha256']: stats['bad'].append([fn, 'sha']); continue
    if rec['how'] == 'chart P1a':
        R2 = chart_image_S(Pd)
        if sum(1 for c in R2.coeffs() if c < 0) != 0 or len(R2) != rec['chart']['terms'] or [str(R2(*pt)) for pt in FBPTS2] != rec['chart']['vals']:
            stats['bad'].append([fn, 'chart image differs or negative']); continue
        if T[0] == 0 and len(R2.subs({'sig': 0})) > 0: stats['t0_nonzero_bnd'] += 1
        stats['ok'] += 1; stats['terms'] += len(Pd); stats['how']['chart P1a'] = stats['how'].get('chart P1a', 0) + 1
        vv = [str(P(*pt)) for pt in PTS]
        if vv != rec['vals']: stats['bad'].append([fn, 'vals']); continue
        stats['vals'][fn] = [rec['key'], vv]; continue
    if rec['how'] == 'chart P1b':
        R2, dE, dF = chart_image(Pd)
        # the worker cleared with d1^dF N1^dE; this route gives d1^(dF+dE) * c1^dE ... = same polynomial
        if sum(1 for c in R2.coeffs() if c < 0) != 0 or len(R2) != rec['chart']['terms'] or [str(R2(*pt)) for pt in FBPTS2] != rec['chart']['vals']:
            stats['bad'].append([fn, 'chart image differs or negative']); continue
        stats['ok'] += 1; stats['terms'] += len(Pd); stats['how']['chart P1b'] = stats['how'].get('chart P1b', 0) + 1
        vv = [str(P(*pt)) for pt in PTS]
        if vv != rec['vals']: stats['bad'].append([fn, 'vals']); continue
        stats['vals'][fn] = [rec['key'], vv]; continue
    L = {tuple(k): Fr(v) for k, v in rec['L']}; s1 = {tuple(k): Fr(v) for k, v in rec['s1']}
    if any(v <= 0 for v in L.values()) or any(v <= 0 for v in s1.values()) or not L: stats['bad'].append([fn, 'sign of L/s1']); continue
    s0 = {}
    for l, cl in L.items():
        for m, cm in Pd.items():
            k = tuple(x + y for x, y in zip(l, m)); s0[k] = s0.get(k, 0) + cl * cm
    for m, cm in s1.items():
        for ga, cg in gd.items():
            k = tuple(x + y for x, y in zip(m, ga)); s0[k] = s0.get(k, 0) - cm * cg
    if any(v < 0 for v in s0.values()): stats['bad'].append([fn, 'negative s0']); continue
    if all(v == 0 for v in s0.values()) and not s1: stats['bad'].append([fn, 'zero']); continue
    # strictness on the boundary sig = 0 (chart S): s0 or s1 nonzero after sig = 0, for t-degree 0 slices
    if ib is not None and T[0] == 0:
        if any(v > 0 and k[ib] == 0 for k, v in s0.items()) or any(k[ib] == 0 for k in s1): stats['t0_nonzero_bnd'] += 1
    stats['ok'] += 1; stats['terms'] += len(Pd); stats['s0_terms'] += sum(1 for v in s0.values() if v)
    stats['how'][rec['how']] = stats['how'].get(rec['how'], 0) + 1
    vv = [str(P(*pt)) for pt in PTS]
    if vv != rec['vals']: stats['bad'].append([fn, 'vals']); continue
    stats['vals'][fn] = [rec['key'], vv]
stats['seconds'] = round(time.time() - t0, 1)
json.dump(stats, open(os.path.join(OUT, f'verify_{SI}_{SN}.json'), 'w'))
print(NET, CH, 'files', stats['files'], 'ok', stats['ok'], 'bad', len(stats['bad']), stats['bad'][:5], 'how', stats['how'], 'terms', stats['terms'], 't0 boundary-strict', stats['t0_nonzero_bnd'], stats['seconds'], 's')
