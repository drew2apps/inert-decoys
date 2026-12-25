"""Builder 1 (symbolic, lib/builder.py) and builder 2 (numeric mod p, lib/builder2_modp.py) agree.

For DFC and DFC_R, r_k and D_k (k = 1..6) from builder 1 are evaluated at random points modulo three primes of about
2^61 and compared with builder 2's values at the same points.  The polynomials have total degree <= 13 and integer
coefficients below 2^40, so agreement at 3 random points per prime makes an error less likely than 3*(13/2^61)^3.
Planted control --plant typo: builder 2 with the last reaction's product changed (MpF -> M+F becomes MpF -> Mp+F).
usage: python3 -I builders_agree.py [--plant typo]
"""
import sys, os, random
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
from lib import builder, builder2_modp as B2, runinfo as RI
from lib.polyeval import eval_flint_mod, PRIMES
plant = sys.argv[sys.argv.index('--plant') + 1] if '--plant' in sys.argv else None
if plant == 'typo':
    orig = B2.reactions
    def bad(net, c):
        R = orig(net, c)
        lhs, rhs, v = R[7]
        R[7] = (lhs, ('Mp', 'F'), v)
        return R
    B2.reactions = bad
rng = random.Random(20261223)
ok = True; info = {}
for net in ('DFC', 'DFC_R'):
    ctx, names, r, D = builder.build(net)
    nc = sum(1 for n in names if n.startswith('c'))
    RI.log(net, 'builder 1: r terms', [len(p) for p in r], 'D terms', [len(p) for p in D])
    mism = 0; npts = 0
    for p in PRIMES:
        for _ in range(3):
            xs = [rng.randrange(1, p) for _ in names]
            try:
                rv, Dv = B2.rD_mod(net, xs[:nc], xs[nc:], p)
            except AssertionError as e:
                RI.log('builder 2 structural check failed:', e); mism += 1; continue
            npts += 1
            for k in range(1, 7):
                if eval_flint_mod(r[k], xs, p) != rv[k]: mism += 1
                if eval_flint_mod(D[k], xs, p) != Dv[k]: mism += 1
    RI.log(net, 'points', npts, 'mismatches', mism)
    info[net] = dict(r_terms=[len(x) for x in r], D_terms=[len(x) for x in D], mismatches=mism)
    ok = ok and mism == 0
exp = {'DFC': ([1, 11, 42, 80, 79, 37, 6], [0, 1, 10, 36, 61, 49, 19]),
       'DFC_R': ([1, 22, 169, 580, 904, 560, 96], [0, 2, 38, 244, 652, 688, 304])}
for net in exp:
    if (info[net]['r_terms'], info[net]['D_terms']) != exp[net]:
        ok = False; RI.log(net, 'term counts differ from the recorded ones')
RI.finish(ok, plant=plant, **info)
