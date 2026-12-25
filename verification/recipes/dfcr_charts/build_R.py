# DFC_R (NINE_R) conditions in binding-flux variables b1 = c0+c2, b2 = c1+c3, b3 = c1+c4, b4 = c0+c5, hM dropped:
#   Wz (H4(a)), and Theorem FB's E*Z0, E*K_c, E*K_m1 .
# r_k, D_k from builder 1 (lib/builder.py, DFC_R, variables c0..c5) and rewritten with c2 = b1-c0 etc.
# Each condition is written by d0-slice (d0 = deg c0 + deg b1 + deg b4, kept by the expansion b -> c + c'):
#   R_<name>/<d0>.json (dict over the 14 names c0,c1,b1..b4,hMp..hMpF) + MANIFEST.json.
# usage: python3 -I build_R.py NAME[,NAME...]      (NAME in Wz, H2rp, FBZ0, FBKc, FBKm1, R9psi3, R9s4, R9a2q, R10U3, R10un, R10s1, R10lq)
import sys, os, json, time, resource
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); sys.path.insert(0, ROOT)
WORK = os.environ.get('RECIPE_WORK', os.path.join(ROOT, 'out', 'dfcr_charts')); os.makedirs(WORK, exist_ok=True); os.chdir(WORK)
import flint
from lib import builder, jstore
T0 = time.time()
def log(*a): print('%7.1fs %5.2fGB' % (time.time() - T0, resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1048576), *a, flush=True)
_ctx, _nm, _r, _D = builder.build('DFC_R')          # builder 1, variables c0..c5, hMp..hMpF (hM removed)
names = _nm[:6] + ['hM'] + _nm[6:]
rd = [{tuple(int(x) for x in e[:6]) + (0,) + tuple(int(x) for x in e[6:]): int(c) for e, c in p.to_dict().items()} for p in _r]
Dd = [{tuple(int(x) for x in e[:6]) + (0,) + tuple(int(x) for x in e[6:]): int(c) for e, c in p.to_dict().items()} for p in _D]
assert names[:6] == ['c0', 'c1', 'c2', 'c3', 'c4', 'c5'] and names[6] == 'hM'
KEEP = ['c0', 'c1', 'b1', 'b2', 'b3', 'b4'] + names[7:]
ctx = flint.fmpz_mpoly_ctx.get(tuple(KEEP), 'deglex'); g = ctx.gens()
SUB = [g[0], g[1], g[2] - g[0], g[3] - g[1], g[4] - g[1], g[5] - g[0]]      # c0, c1, c2 = b1-c0, c3 = b2-c1, c4 = b3-c1, c5 = b4-c0
def conv(p):
    out = ctx.from_dict({}); pw = {}
    for e, c in p.items():
        if int(e[6]): raise ValueError('hM')
        t = ctx.from_dict({tuple([0] * len(KEEP)): int(c)})
        for i in range(6):
            k = int(e[i])
            if k:
                if (i, k) not in pw: pw[(i, k)] = SUB[i] ** k
                t = t * pw[(i, k)]
        mono = [0] * 6 + [int(x) for x in e[7:]]
        out = out + t * ctx.from_dict({tuple(mono): 1})
    return out
r = [conv(p) for p in rd]; D = [conv(p) for p in Dd]
log('r terms (b)', [len(p) for p in r], 'D terms (b)', [len(p) for p in D])
E = -D[6]; Ea = [E * r[k] + r[6] * D[k] for k in range(7)]
r1, r2, r3, r4, r5, r6 = r[1:7]
N0 = r1 * r2 * r5 - r3 * r5 - r1 * r1 * r6; D3 = r1 * r2 * r3 - r3 * r3 - r1 * r1 * r4 + r1 * r5
K0 = r1 ** 2 * r6 - r1 * r2 * r5 + r3 * r5
jstore.dump({'names': KEEP, 'r': [{tuple(int(x) for x in e): int(c) for e, c in p.to_dict().items()} for p in r], 'D': [{tuple(int(x) for x in e): int(c) for e, c in p.to_dict().items()} for p in D]}, 'rD_R_b.json')
def EKc(): return r1 * (Ea[5] * r5 - Ea[4] * r6) - r5 * (Ea[1] * r5 - Ea[4] * r2)
B = {'Wz': lambda: (E * r2 + r6 * D[2]) * K0 + D3 * (E * r4 + r6 * D[4]),
     'H2rp': lambda: (D[3] * r1 - D[1] * r3) * r3 * (r3 * r3 - 3 * r1 * r5) - r1 * (D[5] * r1 - D[1] * r5) * (r3 * r3 - 2 * r1 * r5),   # H2r' (route W), h-free
     'FBZ0': lambda: Ea[5] * (r4 * r5 - r3 * r6) - Ea[3] * r5 * r6, 'FBKc': EKc,
     'N2Y': lambda: E * (r5 * r5 - r4 * r6) + r6 * (r5 * D[5] - r6 * D[4]),   # Y > 0 at the fold: N2 = E*Y(h*)
     'N5a': lambda: E * r2 * (2 * r2 * r2 - 9 * r4) + r6 * (2 * D[2] * r2 * r2 - 3 * D[2] * r4 - 6 * r2 * D[4]),   # (R4): H5 for DFC_R
     'FBKm1': lambda: D3 * (r5 * (Ea[4] * r4 - Ea[3] * r5) + r3 * (Ea[5] * r5 - Ea[4] * r6)) - N0 * EKc(),
     # further low-frequency conditions: -E*psi3, E*s4, E*(a2*den - 2*num)
     'R9psi3': lambda: -(r3 * Ea[2] + E * r1 * r4 - r1 * r3 * Ea[1]),
     'R9s4': lambda: Ea[1] * r1 - Ea[2] - E * r2,
     'R9a2q': lambda: Ea[2] * (r1 * r2 - r3) - 2 * E * (r1 * r4 - r5),
     # U3, u~(q) den^2, and (information only) E*s1, E^2*lq(q)*den
     'R10U3': lambda: r1 * r1 * Ea[1] - E * (r1 * r2 - r3),
     'R10un': lambda: -r3 * (r1 * r4 - r5) ** 2 + r1 * r4 * (r1 * r4 - r5) * (r1 * r2 - r3) - r1 * r6 * (r1 * r2 - r3) ** 2,
     'R10s1': lambda: Ea[4] * r4 + Ea[2] * r6 - Ea[5] * r3 - Ea[3] * r5,
     'R10lq': lambda: (Ea[1] * Ea[4] - E * Ea[5]) * (r1 * r2 - r3) - (Ea[1] * Ea[2] - E * Ea[3]) * (r1 * r4 - r5)}
for nm in sys.argv[1].split(','):
    T = B[nm](); neg = sum(1 for c in T.coeffs() if c < 0); log(nm, 'terms', len(T), 'negative', neg)
    dd = 'R_' + nm; os.makedirs(dd, exist_ok=True); man = {}
    if os.environ.get('BUILD_LOWMEM') != '1':
        sl = {}
        for e, c in T.to_dict().items():
            e = tuple(int(x) for x in e); sl.setdefault(e[0] + e[2] + e[5], {})[e] = int(c)
        del T
        for k, d in sl.items(): jstore.dump(d, '%s/%d.json' % (dd, k)); man[str(k)] = len(d)
        del sl
    else:   # one d0 at a time, reading the terms by index (no whole-polynomial dict)
        n = len(T); ks = set()
        for i in range(n):
            m = T.monomial(i); ks.add(int(m[0] + m[2] + m[5]))
        for k in sorted(ks):
            d = {}
            for i in range(n):
                m = T.monomial(i)
                if int(m[0] + m[2] + m[5]) == k: d[tuple(int(x) for x in m)] = int(T.coefficient(i))
            jstore.dump(d, '%s/%d.json' % (dd, k)); man[str(k)] = len(d); log(nm, 'd0', k, len(d)); del d
        del T
    json.dump(man, open(dd + '/MANIFEST.json', 'w'), indent=0)
    log(nm, 'd0-slices', sorted((int(k), v) for k, v in man.items()))
