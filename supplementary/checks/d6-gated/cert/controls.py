# Planted controls for the gated-LP certificate (DFC by default).
#  C1 (negD): Q_t = r - t*lam*D. For each chosen slice: certify() must fail, and an exact rational witness point
#      with g > 0 and P_planted < 0 is searched (shows the failure is genuine).
#  C3 (gate g+): drop the negative terms of g (region becomes the whole orthant). certify() must fail on slices
#      that take negative values somewhere; a witness point with P < 0 is exhibited.
import sys, os, random, time; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import gslicer, d5slices
from cert import certify
import sympy as sp
NET = sys.argv[1] if len(sys.argv) > 1 else "DFC"; CH = os.environ.get("CH", "T"); NK = int(sys.argv[2]) if len(sys.argv) > 2 else 6
def ev(P, x):
    s = Fr(0)
    for m, c in P.items():
        v = Fr(c)
        for xi, e in zip(x, m):
            if e: v *= xi ** e
        s += v
    return s
import numpy as np
def witness(P, g, tries=1500, seed=3):
    # float screen over random positive points (log-uniform), exact confirmation of the best candidates
    rng = np.random.default_rng(seed); n = len(next(iter(P)))
    E = np.array(list(P), dtype=float); C = np.array([float(v) for v in P.values()])
    Eg = np.array(list(g), dtype=float) if g else None; Cg = np.array([float(v) for v in g.values()]) if g else None
    X = rng.integers(1, 60, size=(tries, n)) / rng.integers(1, 60, size=(tries, n)); X = X ** rng.integers(1, 4, size=(tries, n))
    L = np.log(X); vals = np.zeros(tries); ok = np.ones(tries, bool)
    for a in range(0, tries, 25):          # chunks keep memory small (25 x terms floats)
        Z = np.exp(L[a:a + 25] @ E.T); vals[a:a + 25] = (Z * C).sum(1) / Z.sum(1); del Z
        if g is not None: ok[a:a + 25] = (np.exp(L[a:a + 25] @ Eg.T) * Cg).sum(1) > 0
    cand = [i for i in np.argsort(vals) if ok[i] and vals[i] < 0][:20]
    for i in cand:
        x = [Fr(int(a)) for a in []]
        # rebuild the same rational point exactly
        x = [Fr(X[i, j]).limit_denominator(10**8) for j in range(n)]
        if g is not None and ev(g, x) <= 0: continue
        if ev(P, x) < 0: return x
    return None
sl = gslicer.Slicer(NET, CH); H = sl.H
g = {tuple(int(x) for x in m): int(c) for m, c in sp.Poly(sl.s['D6c'], *sp.symbols(H)).as_dict().items()}
gplus = {k: v for k, v in g.items() if v > 0}
T = sl.targets(); rng = random.Random(11)
# C3 on genuine slices with negative coefficients
cand = [k for k in T if k[0] in (1, 2, 3)]; rng.shuffle(cand); n3 = 0
print('C3: gate g+ (negative terms of g dropped)', flush=True)
for k in cand:
    S = sl.slice(k); P = {tuple(int(x) for x in m): int(c) for m, c in zip(S.monoms(), S.coeffs())}
    if min(P.values()) >= 0: continue
    w = witness(P, None)
    if w is None: continue
    r = certify(P, gplus, sl.cH, Ldegs=(1,))
    ok_true = certify(P, g, sl.cH)['how']
    print('  slice', k, 'witness P<0 at', [str(v) for v in w], '| certify with g+:', r['how'], '| with g:', ok_true, flush=True)
    n3 += 1
    if n3 >= NK // 2: break
# C1 planted negD
print('C1: planted Q_t = r - t*lam*D')
s = sl.s; t = sp.Symbol('t')
s['q'] = [sp.expand(2 * q.subs(t, 0) - q) for q in s['q']]
sl2 = gslicer.Slicer.__new__(gslicer.Slicer)
# rebuild slicer pieces with the planted q
import flint
sl2.s = s; sl2.H, sl2.G = s['H'], s['G']; W = s['W']; nH = len(sl2.H)
sl2.cW = flint.fmpz_mpoly_ctx.get(W, 'lex'); sl2.cH = sl.cH; sl2.qs = []
for e in s['q']:
    Pq = d5slices.to_flint(e, sl2.cW, W); parts = {}
    for m, c in zip(Pq.monoms(), Pq.coeffs()):
        parts.setdefault(tuple(int(x) for x in m[nH:]), {})[tuple(int(x) for x in m[:nH])] = int(c)
    sl2.qs.append({kk: sl2.cH.from_dict(v) for kk, v in parts.items()})
sl2.EXP = sl.EXP; sl2.one = sl.one; sl2.nG = sl.nG; sl2.memo = {}
cand = [k for k in sl2.targets() if k[0] % 2 == 1]; rng.shuffle(cand); n1 = 0; fails = 0
for k in cand:
    S = sl2.slice(k)
    if S is None: continue
    P = {tuple(int(x) for x in m): int(c) for m, c in zip(S.monoms(), S.coeffs())}
    if min(P.values()) >= 0: continue
    w = witness(P, g)
    r = certify(P, g, sl.cH, Ldegs=(1,))
    fails += r['how'].startswith('FAILED')
    print('  planted slice', k, 'certify:', r['how'][:40], '| witness (g>0, P<0):', [str(v) for v in w] if w else None, flush=True)
    n1 += 1
    if n1 >= NK: break
print('C1 planted: certify failed on', fails, 'of', n1)
