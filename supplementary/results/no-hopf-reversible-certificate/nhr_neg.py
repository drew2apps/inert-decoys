"""earlier study `no-hopf-reversible-certificate`: negative terms of T on NINE_R and midpoint (2-term AM-GM) partners.
Run: python3 -I nhr_neg.py -> nhr_neg.pkl"""
import pickle, time, itertools, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from nhr_build import build_T
t0 = time.time()
nn, ctx, T = build_T()
n = len(T); print('T terms', n, round(time.time()-t0, 1), flush=True)
negidx = [i for i, cf in enumerate(T.coeffs()) if cf < 0]
neg = {tuple(T.monomial(i)): -int(T.coefficient(i)) for i in negidx}
print('negative', len(neg), round(time.time()-t0, 1), flush=True)
nv = len(nn)
deltas = []
for k in (1, 2, 3):
    for supp in itertools.combinations(range(nv), k):
        vals = [(-2, -1, 1, 2)] * k if k <= 2 else [(-1, 1)] * k
        for v in itertools.product(*vals):
            if v[0] < 0: continue          # delta and -delta give the same pair
            dd = [0]*nv
            for i, x in zip(supp, v): dd[i] = x
            deltas.append(tuple(dd))
print('deltas', len(deltas), flush=True)
cand = {}; pos = {}
for m, k in neg.items():
    L = []
    for dd in deltas:
        m1 = tuple(a+b for a, b in zip(m, dd)); m2 = tuple(a-b for a, b in zip(m, dd))
        if min(m1) < 0 or min(m2) < 0: continue
        a1 = pos.get(m1);
        if a1 is None: a1 = int(T[m1]); pos[m1] = a1
        if a1 <= 0: continue
        a2 = pos.get(m2)
        if a2 is None: a2 = int(T[m2]); pos[m2] = a2
        if a2 <= 0: continue
        L.append((m1, m2))
    cand[m] = L
print('candidates per negative: min', min(len(v) for v in cand.values()), 'max', max(len(v) for v in cand.values()),
      'zero-cand negatives', sum(1 for v in cand.values() if not v), round(time.time()-t0, 1), flush=True)
pickle.dump({'nn': nn, 'neg': neg, 'cand': cand, 'pos': {m: a for m, a in pos.items() if a > 0}}, open('nhr_neg.pkl', 'wb'))
