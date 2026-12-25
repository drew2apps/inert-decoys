"""Delta3 and Delta4 of the pencil Q_t = r + t lambda D (decoy on ME), sliced by the exponents of (t, c0, c1).
q_i = r_i + t D_{i+1} (q_0 = 1 + t D_1), r, D from builder 1 (lib/builder.py, X = ME).  Delta_k is the expansion of the
k x k Hurwitz determinant in q_0..q_6 (sympy, exact); each target slice (fixed exponents of t, c0, c1) is the sum of
the products of the matching slices of the q_i, so slices are disjoint in their monomials and the term counts add.
Prints per k: total terms, negative coefficients, terms of the t^0 part and of the top t-part.
usage: python3 -I delta34.py DFC|DFC_R [3,4]"""
import sys, os, time, resource, itertools
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path.insert(0, ROOT)
import flint, sympy as sp
from lib import builder
net = sys.argv[1]; KS = [int(x) for x in (sys.argv[2] if len(sys.argv) > 2 else '3,4').split(',')]
T0 = time.time()
def log(*a): print('[%6.1fs %5.2fGB]' % (time.time() - T0, resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1048576), *a, flush=True)
ctx0, names, r0, D0 = builder.build(net, X='ME')
V = list(names) + ['t']; ctx = flint.fmpz_mpoly_ctx.get(tuple(V), 'lex')
lift = lambda p: ctx.from_dict({tuple(int(x) for x in e) + (0,): int(c) for e, c in p.to_dict().items()})
r = [lift(p) for p in r0]; D = [lift(p) for p in D0] + [ctx.from_dict({})]
t = ctx.gens()[-1]
q = [r[i] + t * D[i + 1] for i in range(7)]
if os.environ.get('PLANT') == 'flip':          # planted error: one coefficient of r3 negated
    e0, c0_ = next(iter(r[3].to_dict().items())); q[3] = q[3] - 2 * ctx.from_dict({e0: c0_})
SV = [V.index('t'), V.index('c0'), V.index('c1')]
def split(P):
    out = {}
    for e, c in P.to_dict().items():
        out.setdefault(tuple(int(e[i]) for i in SV), {})[e] = c
    return {k: ctx.from_dict(v) for k, v in out.items()}
qs = [split(p) for p in q]
log('q slices', [len(x) for x in qs])
Q = sp.symbols('q0:7')
def Hsym(k): return sp.Matrix(k, k, lambda i, j: Q[2 * (j + 1) - (i + 1)] if 0 <= 2 * (j + 1) - (i + 1) <= 6 else 0)
for k in KS:
    EXP = sp.Poly(sp.expand(Hsym(k).det()), *Q).as_dict()
    terms = []      # (coefficient, list of factor indices)
    for m, c in EXP.items():
        fac = [i for i, e in enumerate(m) for _ in range(e)]
        terms.append((int(c), fac))
    # all target keys
    targets = set()
    for c, fac in terms:
        keys = [(0, 0, 0)]
        for i in fac:
            keys = {tuple(a + b for a, b in zip(k1, k2)) for k1 in keys for k2 in qs[i]}
        targets |= set(keys)
    tmax = max(k_[0] for k_ in targets)
    tot = neg = n0 = ntop = 0; big = 0
    outer = sorted({(k_[0], k_[1]) for k_ in targets})
    for (T, C0) in outer:
        accd = {}                       # c1 exponent -> polynomial (target slice (T, C0, c1))
        for c, fac in terms:
            cur = {(0, 0, 0): None}
            for j, i_ in enumerate(fac):
                nxt = {}
                for k1, P1 in cur.items():
                    for k2, P2 in qs[i_].items():
                        nk = (k1[0] + k2[0], k1[1] + k2[1], k1[2] + k2[2])
                        if nk[0] > T or nk[1] > C0:
                            continue
                        if j == len(fac) - 1 and (nk[0] != T or nk[1] != C0):
                            continue
                        pr = P2 if P1 is None else P1 * P2
                        nxt[nk] = pr if nk not in nxt else nxt[nk] + pr
                cur = nxt
            for k1, P1 in cur.items():
                accd[k1[2]] = c * P1 if k1[2] not in accd else accd[k1[2]] + c * P1
        for c1e, acc in accd.items():
            n = len(acc)
            if n == 0:
                continue
            cf = acc.coeffs(); nn = sum(1 for x in cf if x < 0); del cf
            tot += n; neg += nn; big = max(big, n)
            if T == 0: n0 += n
            if T == tmax: ntop += n
        del accd
    log('%s Delta%d: %d terms, %d negative; t^0 part %d terms; t^%d part %d terms; %d slices, largest %d terms' % (net, k, tot, neg, n0, tmax, ntop, len(targets), big))
