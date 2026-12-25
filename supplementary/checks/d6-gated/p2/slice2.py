# Second implementation for one slice of Conjecture 33(b), case D6 > 0, X = M (chart pieces P2 and P1a of charts.py):
# Delta5(q') restricted to fixed degrees (t, a, b) = T, where q'_i = (prod of chart denominators) * q_i(substituted),
# q_i = r_i + t*D_(i+1) (q6 = r6). Independent of chart_sliced.py: the substitution is done in python-flint (degree <= 1
# in each substituted variable: q = A + B x -> A d + B n), D6's h-free factor is removed with flint's factor(), and the
# 5x5 Hurwitz determinant is a Laplace expansion over column prefixes on slice dictionaries (keys = degrees in t, a, b),
# truncated at T. Prints terms, negatives, boundary counts and values at chart_sliced.py's three random points.
# usage: NET=DFC_R python3 -I slice2.py PIECE t a b [BND]      (a or b may be '-': all degrees)
import sys, os, pickle, random, time, resource
import sympy as sp, flint
HERE = os.path.dirname(os.path.abspath(__file__))
piece = sys.argv[1]; T = tuple(None if x == '-' else int(x) for x in sys.argv[2:5]); BND = sys.argv[5].split(',') if len(sys.argv) > 5 else []
NET = os.environ.get('NET', 'DFC_R'); t0 = time.time()
d = pickle.load(open(os.path.join(HERE, '..', '%s_M.pkl' % NET), 'rb'))      # written by ../build.py in this run
V0 = d['vars']
if piece == 'P2': NEWV = ['tau', 'w']; SUBV = ['hMpp', 'hMppF']
elif piece == 'P1a': NEWV = ['sig', 'z']; SUBV = ['hE', 'hME']
elif piece == 'P1b': NEWV = ['tau', 'rho', 'z']; SUBV = ['hMpp', 'hMppF', 'hME']
else: raise SystemExit('pieces P2, P1a, P1b')
# ring of chart_sliced.py: original vars without the substituted ones, then the new ones, then t (same order => same points)
W = [n for n in V0 + ['t'] if n not in SUBV] + NEWV; W = [x for x in W if x != 't'] + ['t']
BIG = V0 + NEWV + ['t']; cb = flint.fmpz_mpoly_ctx.get(BIG, 'lex'); g = dict(zip(BIG, cb.gens()))
S = sp.symbols(BIG)
def conv(s):
    e = sp.expand(sp.sympify(s))
    return cb.from_dict({}) if e == 0 else cb.from_dict({tuple(int(x) for x in m): int(c) for m, c in sp.Poly(e, *S).as_dict().items()})
r = [conv(s) for s in d['r']]; D = [conv(s) for s in d['D']]
SGN = -1 if os.environ.get('PLANT') == 'negD' else 1     # planted control: Q_t = r - t*lam*D (wrong sign)
q = [r[i] + SGN * g['t'] * D[i + 1] if i + 1 <= 6 else r[i] for i in range(7)]
def deg(p, x): return p.degrees()[BIG.index(x)] if not p.is_zero() else -1
def lin(p, x):        # p = A + B x
    assert deg(p, x) <= 1; A = p.subs({x: 0}); B = p.derivative(x); return A, B
def subst(p, x, val): gg = [g[n] for n in BIG]; gg[BIG.index(x)] = val; return p.compose(*gg)
hE, hMp, hMpp, hF = g['hE'], g['hMp'], g['hMpp'], g['hF']
if piece == 'P2':
    tau, w = g['tau'], g['w']
    q = [subst(x, 'hMpp', hE + tau) for x in q]
    K2 = hE * hF * (hE + tau) + hE * hF * hMp + hE * hMp * (hE + tau) + hF * hMp * (hE + tau)   # K2 at hMpp = hE + tau
    n_, d_ = K2 + w, hMp * tau
    q2 = []
    for x in q: A, B = lin(x, 'hMppF'); q2.append(A * d_ + B * n_)
    q = q2
elif piece == 'P1b':
    tau, rho, z = g['tau'], g['rho'], g['z']
    q = [subst(x, 'hMpp', hE + tau) for x in q]
    K2 = hE * hF * (hE + tau) + hE * hF * hMp + hE * hMp * (hE + tau) + hF * hMp * (hE + tau)
    n1, d1 = K2, hMp * tau * (1 + rho)                         # hMppF = n1/d1
    D6 = D[6]; c, facs = D6.factor()
    pre = cb.from_dict({tuple([0] * len(BIG)): int(c)})
    for f, m in facs:
        if not any(deg(f, h) > 0 for h in ['hMp', 'hMpp', 'hE', 'hF', 'hME', 'hMpE', 'hMppF', 'hMpF']): pre = pre * f ** m
    D6s, rem = divmod(D6, pre); assert rem.is_zero()
    D6s = subst(D6s, 'hMpp', hE + tau); c0, c1 = lin(D6s, 'hME')
    a0, b0 = lin(c0, 'hMppF'); a1, b1 = lin(c1, 'hMppF')
    N0, N1 = a0 * d1 + b0 * n1, a1 * d1 + b1 * n1               # c0 = N0/d1, c1 = N1/d1
    n2, d2 = z * d1 - N0, N1                                     # hME = (z - c0)/c1 = n2/d2
    gg_ = n2.gcd(d2)
    if os.environ.get('P1B_GCD') == '1' and not gg_.is_one(): n2, d2 = n2 // gg_, d2 // gg_
    q2 = []
    for x in q:
        A, B = lin(x, 'hMppF')                                   # x = A + B hMppF, A, B linear in hME
        A0, A1 = lin(A, 'hME'); B0, B1 = lin(B, 'hME')
        q2.append(A0 * d1 * d2 + A1 * d1 * n2 + B0 * n1 * d2 + B1 * n1 * n2)
    q = q2
    print('gcd(n2, d2) terms', len(gg_), flush=True)
else:
    sig, z = g['sig'], g['z']
    q = [subst(x, 'hE', hMpp + sig) for x in q]
    D6 = D[6]; c, facs = D6.factor()
    pre = cb.from_dict({tuple([0] * len(BIG)): int(c)})
    for f, m in facs:
        if not any(deg(f, h) > 0 for h in ['hMp', 'hMpp', 'hE', 'hF', 'hME', 'hMpE', 'hMppF', 'hMpF']): pre = pre * f ** m
    D6s, rem = divmod(D6, pre); assert rem.is_zero()
    D6s = subst(D6s, 'hE', hMpp + sig); c0, c1 = lin(D6s, 'hME')
    assert all(cc > 0 for cc in c1.coeffs())
    q2 = []
    for x in q: A, B = lin(x, 'hME'); q2.append(A * c1 + B * (z - c0))
    q = q2
# slice dictionaries over (t, a, b)
it, ia, ib = BIG.index('t'), BIG.index('a'), BIG.index('b')
def sl(p):
    out = {}
    for e, c in p.to_dict().items():
        k = (e[it], e[ia], e[ib]); out.setdefault(k, {})[e] = c
    return {k: cb.from_dict(v) for k, v in out.items()}
qs = [sl(x) for x in q]
def le(k): return all(y is None or x <= y for x, y in zip(k, T))
def mul(A, B):
    out = {}
    for ka, pa in A.items():
        for kb, pb in B.items():
            k = tuple(x + y for x, y in zip(ka, kb))
            if le(k):
                pr = pa * pb; out[k] = out[k] + pr if k in out else pr
    return out
def add(A, B, s=1):
    out = dict(A)
    for k, p in B.items(): out[k] = out[k] + s * p if k in out else s * p
    return out
Hm = [[(2 * (j + 1) - (i + 1)) for j in range(5)] for i in range(5)]   # entry index into q, valid if 0..6
memo = {}
def minor(rows, col):   # det of the submatrix with these rows and columns col..4 (Laplace along column col)
    if col == 5: return {(0, 0, 0): cb.from_dict({tuple([0] * len(BIG)): 1})}
    key = (rows, col)
    if key in memo: return memo[key]
    acc = {}
    for pos, i in enumerate(rows):
        k = Hm[i][col]
        if not (0 <= k <= 6): continue
        sub_ = minor(rows[:pos] + rows[pos + 1:], col + 1)
        if not sub_: continue
        term = mul({kk: p for kk, p in qs[k].items() if le(kk)}, sub_)
        acc = add(acc, term, -1 if pos % 2 else 1)
    memo[key] = acc; return acc
full = minor((0, 1, 2, 3, 4), 0); res = None
for k, p in full.items():
    if all(y is None or x == y for x, y in zip(k, T)): res = p if res is None else res + p
mem = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1048576
if res is None: print('slice', T, 'zero'); raise SystemExit
n = len(res); ng = sum(1 for c in res.coeffs() if c < 0)
bl = []
for b in BND:
    R0 = res.subs({b: 0}); bl.append('boundary %s=0: terms %d negative %d' % (b, len(R0), sum(1 for c in R0.coeffs() if c < 0)))
random.seed(1219 + len(W)); PTS = [{x: random.randint(1, 9) for x in W} for _ in range(3)]
vals = [int(res(*[pt.get(nm, 0) if nm in W else 0 for nm in BIG])) for pt in PTS]
print('slice', dict(zip(['t', 'a', 'b'], T)), 'terms', n, 'negative', ng, '; '.join(bl), '(%.1fs, peak %.2f GB)' % (time.time() - t0, mem), 'vals', vals, flush=True)
