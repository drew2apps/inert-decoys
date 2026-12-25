"""earlier study `no-hopf-reversible-certificate`: build a 2-term AM-GM cover of the negative terms of T (exact rationals).
For a negative term -k x^m and positive terms A x^{m1}, B x^{m2} with m1 + m2 = 2m:
 al x^{m1} + be x^{m2} - k x^m >= 0 on the open orthant whenever al, be > 0 and 4 al be >= k^2.
Greedy: each negative uses one pair with al = be = k/2 (exact), capacity tracked per positive monomial.
Writes nhr_cert.json: list of [m, k, m1, al, m2, be]. Run: python3 -I nhr_alloc.py"""
import pickle, json
from fractions import Fraction as F
d = pickle.load(open('nhr_neg.pkl', 'rb'))
neg, cand, pos = d['neg'], d['cand'], d['pos']
cap = {m: F(a) for m, a in pos.items()}
cert = []; fail = []
for m in sorted(neg, key=lambda m: len(cand[m])):         # most constrained first
    k = F(neg[m]); best = None
    for m1, m2 in cand[m]:
        sl = min(cap[m1], cap[m2])
        if best is None or sl > best[0]: best = (sl, m1, m2)
    sl, m1, m2 = best
    if sl >= k/2:
        cap[m1] -= k/2; cap[m2] -= k/2; cert.append((m, k, m1, k/2, m2, k/2))
    else:
        # try unbalanced: al = cap[m1], be = k^2/(4 al) <= cap[m2]?
        ok = False
        for m1, m2 in cand[m]:
            for x1, x2 in ((m1, m2), (m2, m1)):
                if cap[x1] > 0 and k*k/(4*cap[x1]) <= cap[x2]:
                    al = cap[x1]; be = k*k/(4*al)
                    cap[x1] -= al; cap[x2] -= be; cert.append((m, k, x1, al, x2, be)); ok = True; break
            if ok: break
        if not ok: fail.append(m)
print('negatives', len(neg), 'covered', len(cert), 'failed', len(fail))
print('distinct positive monomials used', len({c[2] for c in cert} | {c[4] for c in cert}))
print('min remaining capacity on used monomials', min(min(cap[c[2]], cap[c[4]]) for c in cert))
assert not fail and all(al == be == k/2 for m, k, m1, al, m2, be in cert)
# Lean-friendly form: 2 T = R + sum_j k_j x^{w_j} (x^{dp_j} - x^{dm_j})^2, R with nonnegative integer coefficients
rows = []
for m, k, m1, al, m2, be in cert:
    m = [int(x) for x in m]; m1 = [int(x) for x in m1]; m2 = [int(x) for x in m2]
    dl = [a - b for a, b in zip(m1, m)]
    dp = [max(x, 0) for x in dl]; dm = [max(-x, 0) for x in dl]
    w = [a - p - q for a, p, q in zip(m, dp, dm)]
    assert min(w) >= 0 and k.denominator == 1
    rows.append({'k': int(k), 'w': w, 'dp': dp, 'dm': dm, 'neg_monomial': m})
json.dump({'vars': list(d['nn']),
           'statement': '2*T = R + sum_j k_j * x^w_j * (x^dp_j - x^dm_j)^2 with R having only nonnegative coefficients; each row cancels the negative term -k_j x^(w_j+dp_j+dm_j) of T',
           'rows': rows}, open('nhr_cert.json', 'w'), indent=None)
print('rows', len(rows), 'max k', max(r['k'] for r in rows))
