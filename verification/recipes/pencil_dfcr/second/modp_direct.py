# Independent evaluation of every (t,a,b) slice of the region-substituted Delta5 of the DFC_R (X = ME) pencil at the
# 3 random points mod p = 2^61 - 1 used by second_slice.py (seed 20261220). Shares no code with either slice
# implementation: r, D from build.py (../DFC_R_ME.json, sympy strings), the chart map evaluated as numbers mod p
# (hMpp = (hE hM + tau)/g, hMppF = (g K + z)/(g hMp tau)), (t, a, b) kept symbolic, the 5x5 Hurwitz determinant by
# cofactor expansion over Z/p[t,a,b], times the multiplier (g * g hMp tau)^5.
# Output: modp_direct.json  {"t,a,b": [value at point 0, 1, 2]}  (value = slice coefficient * t^i a^j b^k mod p).
import os, sys, json, random
import sympy as sp, flint
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
P61 = (1 << 61) - 1
Wt = ['hM','hMp','hE','hF','hMpE','hMpF','a','b','u1','u2','u3','u4','tau','z','t']
random.seed(20261220); MPTS = [{w: random.randrange(1, P61) for w in Wt} for _ in range(3)]
d = json.load(open('../DFC_R_ME.json'))      # written by build.py in this run
V = d['vars']
cz = flint.fmpz_mpoly_ctx.get(V, 'lex')
def conv(s):
    e = sp.sympify(s)
    if e == 0: return cz.from_dict({})
    return cz.from_dict({tuple(int(x) for x in m): int(k) for m, k in sp.Poly(e, *sp.symbols(V)).as_dict().items()})
r = [conv(s) for s in d['r']]; D = [conv(s) for s in d['D']]
cm = flint.nmod_mpoly_ctx.get(('t', 'a', 'b'), ordering='lex', modulus=P61)
T, A_, B_ = cm.gens(); ZERO = cm.from_dict({})
ia, ib = V.index('a'), V.index('b')
inv = lambda x: pow(x % P61, P61 - 2, P61)
def det(M):
    if len(M) == 1: return M[0][0]
    acc = ZERO
    for j, x in enumerate(M[0]):
        if not x.is_zero():
            minor = det([row[:j] + row[j + 1:] for row in M[1:]])
            acc = acc + x * minor if j % 2 == 0 else acc - x * minor
    return acc
out = {}
for n, pt in enumerate(MPTS):
    g = (pt['hE'] + pt['hM']) % P61
    hMpp = (pt['hE'] * pt['hM'] + pt['tau']) * inv(g) % P61
    K = (pt['hE']*pt['hF']*pt['hM']*pt['hMp'] + hMpp*(pt['hE']*pt['hF']*pt['hM'] + pt['hE']*pt['hF']*pt['hMp']
         + pt['hE']*pt['hM']*pt['hMp'] + pt['hF']*pt['hM']*pt['hMp'])) % P61
    C = g * pt['hMp'] * pt['tau'] % P61
    hMppF = (g * K + pt['z']) * inv(C) % P61
    val = {v: pt[v] for v in V if v in pt}; val['hMpp'] = hMpp; val['hMppF'] = hMppF
    fix = {v: val[v] for v in V if v not in ('a', 'b')}
    def red(P):
        Q = P.subs(fix); dd = {}
        for m, c in zip(Q.monoms(), Q.coeffs()):
            k = (0, m[ia], m[ib]); dd[k] = (dd.get(k, 0) + int(c)) % P61
        return cm.from_dict({k: c for k, c in dd.items() if c})
    rr = [red(P) for P in r]; DD = [red(P) for P in D]
    q = [rr[i] + T * DD[i + 1] if i < 6 else rr[i] for i in range(7)]
    H = [[q[2 * (j + 1) - (i + 1)] if 0 <= 2 * (j + 1) - (i + 1) <= 6 else ZERO for j in range(5)] for i in range(5)]
    D5 = det(H) * pow(g * C % P61, 5, P61)
    for m, c in zip(D5.monoms(), D5.coeffs()):
        key = '%d,%d,%d' % tuple(m)
        v = int(c) * pow(pt['t'], m[0], P61) * pow(pt['a'], m[1], P61) * pow(pt['b'], m[2], P61) % P61
        out.setdefault(key, [None, None, None])[n] = str(v)
    print('point', n, 'nonzero slices', len(D5), flush=True)
json.dump(out, open('modp_direct.json', 'w'), indent=0)
print('slices with a value:', len(out))
