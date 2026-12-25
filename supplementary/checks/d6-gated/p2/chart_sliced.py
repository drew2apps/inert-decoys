# Memory-bounded version of chart_check.py (Conjecture 33(b), case D6 > 0, X = M) for one chart piece.
# The chart substitutes some variables x = n_x/d_x (charts.py; P1a and P1b also hME = (z - c0)/c1). Each
# coefficient q_i of Q_t = r + t*lam*D has degree <= 1 in every substituted variable (asserted), so
# q_i' = prod_x d_x * q_i(substituted) is a polynomial, and Delta5(q') = (prod_x d_x)^5 * Delta5(q)(substituted)
# (Delta5 is homogeneous of degree 5 in q0..q6). The multiplier is a product of positive-coefficient polynomials
# (chart_signs.py), so Delta5(q') > 0 on the chart iff Delta5 > 0 there; when Delta5 has degree 5 in every
# substituted variable this is exactly the polynomial chart_check.py tests.
# Delta5(q') is formed slice by slice (fixed degree in t and in the SPLIT variables) from the 13-term expansion of
# Delta5 in q0..q6; each slice's coefficient signs are counted, BND boundaries are checked, and the slices are
# evaluated at random integer points whose sum is compared with an independent exact evaluation (Fractions).
# Usage: NET=DFC_R [BND=w] [SHARD=i/n] python3 -I chart_sliced.py PIECE [SPLIT comma list]
import sympy as sp, pickle, sys, time, random, resource, os, re, ast
from fractions import Fraction as Fr
import flint
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from charts import charts
piece = sys.argv[1]
SPLIT = sys.argv[2].split(',') if len(sys.argv) > 2 and sys.argv[2] else []
NET = os.environ.get('NET', 'DFC')
SI, SN = map(int, os.environ.get('SHARD', '0/1').split('/'))
BND = [b for b in os.environ.get('BND', '').split(',') if b]
def mem(): return f'{resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1048576:.2f} GB'
def log(*a): print(*a, flush=True)
d = pickle.load(open(f'{NET}_M.pkl', 'rb'))                # written by ../build.py in this run
V = d['vars'] + ['t']; S = sp.symbols(V)
rE = [sp.sympify(s) for s in d['r']]; DE = [sp.sympify(s) for s in d['D']]
tS = sp.Symbol('t')
SGN = -1 if os.environ.get('PLANT') == 'negD' else 1   # planted control: Q_t = r - t*lam*D (wrong sign)
qE = [sp.expand(rE[i] + SGN * tS * (DE[i + 1] if i + 1 <= 6 else 0)) for i in range(7)]
CH, vv, z = charts(); sub, newv = CH[piece]; sub = dict(sub)
_D6 = sp.factor(DE[6]); _pre = sp.Mul(*[f**m for f, m in sp.factor_list(_D6)[1] if not any(str(s_).startswith('h') for s_ in f.free_symbols)])
D6s = sp.expand(sp.cancel(DE[6] / _pre))
hME = vv['hME']; c1 = sp.expand(sp.diff(D6s, hME)); c0 = sp.expand(D6s - hME * c1)
if piece in ('P1a', 'P1b'):
    c0s = sp.together(c0.subs(sub)); c1s = sp.together(c1.subs(sub))
    sub[hME] = sp.together((z - c0s) / c1s); newv = newv + [z]
subvars = list(sub.keys())
for x in subvars:
    for i in range(7): assert sp.degree(qE[i], x) <= 1, ('degree', x, i)
W = [n for n in V if sp.Symbol(n) not in subvars] + [str(x) for x in newv]
W = [w for w in W if w != 't'] + ['t']
Sw = sp.symbols(W)
cw = flint.fmpz_mpoly_ctx.get(W, 'lex')
def conv(e):
    e = sp.expand(e)
    return cw.from_dict({}) if e == 0 else cw.from_dict({tuple(int(x) for x in m): int(c) for m, c in sp.Poly(e, *Sw).as_dict().items()})
ND = {x: sp.fraction(sp.together(e)) for x, e in sub.items()}
mult = sp.Mul(*[ND[x][1] for x in subvars])
t0 = time.time(); qp = []
for i in range(7):
    e = qE[i]
    # substitute: since e has degree <= 1 in each x, multiply by prod d_x and replace x by n_x/d_x
    e2 = sp.expand(sp.cancel(sp.together(e.subs({x: ND[x][0] / ND[x][1] for x in subvars}) * mult)))
    qp.append(conv(e2))
log(NET, piece, 'substituted', [str(x) for x in subvars], 'new', [str(x) for x in newv], 'q\' terms', [len(x) for x in qp], round(time.time() - t0, 1), 's', mem())

qs = sp.symbols('q0:7')
def Hsym(k): return sp.Matrix(k, k, lambda i, j: qs[2*(j+1)-(i+1)] if 0 <= 2*(j+1)-(i+1) <= 6 else 0)
EXP = sp.Poly(sp.expand(Hsym(5).det()), *qs).as_dict()
SV = ['t'] + SPLIT
def tslice(P, var, k):
    g = cw.gens()[W.index(var)]; Q = P
    for _ in range(k): Q = Q.derivative(var)
    f = 1
    for j in range(2, k + 1): f *= j
    Q = Q.subs({var: 0})
    return (Q / f if f > 1 else Q) * g**k
def split(P):
    res = {(): P}
    for v in SV:
        new = {}
        for key, Q in res.items():
            for k in range(Q.degrees()[W.index(v)] + 1):
                Sl = tslice(Q, v, k)
                if not Sl.is_zero(): new[key + (k,)] = Sl
        res = new
    return res
qsl = [split(x) for x in qp]
def addk(a, b): return tuple(x + y for x, y in zip(a, b))
targets = set()
for m in EXP:
    combos = {tuple([0] * len(SV))}
    for i, e in enumerate(m):
        for _ in range(e): combos = {addk(c, k) for c in combos for k in qsl[i]}
    targets |= combos
targets = sorted(targets)
if os.environ.get('LIST_TARGETS'): print(len(targets), [(i, T) for i, T in enumerate(targets) if T[0] % 2 == 1][:40]); sys.exit(0)
mine = set(targets[(len(targets) * SI) // SN:(len(targets) * (SI + 1)) // SN])
DONE = set()
if os.environ.get('RESUME'):
    for fn in os.environ['RESUME'].split(','):
        if not os.path.exists(fn): continue
        for line in open(fn):
            mm = re.match(r'slice (\{.*?\}):', line)
            if mm and 'vals' in line:
                dd = ast.literal_eval(mm.group(1)); DONE.add(tuple(dd[v] for v in SV))
log('slices', len(targets), 'over', SV, 'this shard', len(mine), 'already done', len(DONE & mine))
random.seed(1219 + len(W))
PTS = [{w: random.randint(1, 9) for w in W} for _ in range(3)]
import collections
CACHE_GB = float(os.environ.get('CACHE_GB', '1'))
PP = collections.OrderedDict(); PPbytes = [0]
ONE = cw.from_dict({tuple([0] * len(W)): 1})
def _size(P): return 48 * len(P) + 64 if P is not None else 64
def pprod(idx, key, cache=True):
    # slice (SV-degree == key) of the product of qsl[i], i in idx; memoised (LRU) for prefixes of length <= 4
    if len(idx) == 0: return ONE if all(k == 0 for k in key) else None
    if len(idx) == 1: return qsl[idx[0]].get(key)
    ck = (idx, key)
    if cache and ck in PP: PP.move_to_end(ck); return PP[ck]
    acc = None
    for k2, P2 in qsl[idx[-1]].items():
        k1 = tuple(a - b for a, b in zip(key, k2))
        if min(k1) < 0: continue
        P1 = pprod(idx[:-1], k1)
        if P1 is None: continue
        pr = P1 * P2; acc = pr if acc is None else acc + pr
    if acc is not None and acc.is_zero(): acc = None
    if cache:
        PP[ck] = acc; PPbytes[0] += _size(acc)
        while PPbytes[0] > CACHE_GB * 2**30 and PP:
            _, v = PP.popitem(last=False); PPbytes[0] -= _size(v)
    return acc
CLAIMDIR = os.environ.get('CLAIMDIR')
order = targets
if CLAIMDIR:
    os.makedirs(CLAIMDIR, exist_ok=True)
    st = (len(targets) * SI) // SN; order = targets[st:] + targets[:st]; mine = set(targets)
def claim(T):
    if not CLAIMDIR: return True
    try:
        fd = os.open(os.path.join(CLAIMDIR, '_'.join(map(str, T))), os.O_CREAT | os.O_EXCL | os.O_WRONLY); os.close(fd); return True
    except FileExistsError:
        return False
tot = totneg = 0; acc = [0] * len(PTS)
for T in order:
    if T not in mine or T in DONE: continue
    if not claim(T): continue
    t1 = time.time(); Sl = None
    for m, c in EXP.items():
        facs = []
        for i, e in enumerate(m): facs += [i] * e
        facs.sort(key=lambda i: len(qp[i]))
        P = pprod(tuple(facs), T, cache=False)
        if P is None: continue
        P = P * int(c); Sl = P if Sl is None else Sl + P
    if Sl is None or Sl.is_zero(): continue
    n = len(Sl); ng = sum(1 for c in Sl.coeffs() if c < 0)
    bl = []
    for b in BND:
        R0 = Sl.subs({b: 0}); bl.append(f'boundary {b}=0: terms {len(R0)} negative {sum(1 for c in R0.coeffs() if c < 0)}'); del R0
    vals = [int(Sl(*[pt[w] for w in W])) for pt in PTS]
    tot += n; totneg += ng
    log(f'slice {dict(zip(SV, T))}: terms {n} negative {ng} {"; ".join(bl)} ({time.time()-t1:.1f}s, peak {mem()}) vals {vals}')
    del Sl
log(piece, 'shard', f'{SI}/{SN}', 'terms', tot, 'negative', totneg)
# independent exact evaluation (Fractions; Hurwitz 5x5 by elimination)
def detf(M):
    M = [r[:] for r in M]; n = len(M); dt = Fr(1)
    for c in range(n):
        p = next((i for i in range(c, n) if M[i][c] != 0), None)
        if p is None: return Fr(0)
        if p != c: M[c], M[p] = M[p], M[c]; dt = -dt
        dt *= M[c][c]
        for i in range(c + 1, n):
            f = M[i][c] / M[c][c]
            for j in range(c, n): M[i][j] -= f * M[c][j]
    return dt
for j, pt in enumerate(PTS):
    s1 = {sp.Symbol(k): sp.Integer(v) for k, v in pt.items()}
    full = dict(s1)
    for x in subvars: full[x] = sp.Rational(ND[x][0].subs(s1)) / sp.Rational(ND[x][1].subs(s1))
    def R(e): x = sp.Rational(e.subs(full)); return Fr(int(x.p), int(x.q))
    qv = [R(e) for e in qE]
    H5 = [[qv[2*(jj+1)-(ii+1)] if 0 <= 2*(jj+1)-(ii+1) <= 6 else Fr(0) for jj in range(5)] for ii in range(5)]
    direct = detf(H5) * R(mult) ** 5
    log(f'POINT {j} shard {SI}/{SN} direct {direct}')
log('peak', mem())
