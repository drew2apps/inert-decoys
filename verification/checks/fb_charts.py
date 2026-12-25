"""Region-chart positivity on R0 = {D6 < 0 < r6} (DFC, decoy on M, fold eliminated) of a low-frequency condition:
Theorem FB (FBZ0 = E*Z0, FBKc = E*K_c, FBKm1 = E*K_m1, Wz), Lemma R234(i) (H2rp = P_delta) and
Lemma R234(iii) (N5a).  H5r (the weaker form 6 a4 <= a2 r2) must show negative coefficients (control).

The condition (lib/conditions.py, from builder 1) is split exactly by its (c0, c1)-exponents ("slices"); each slice is
mapped by both region charts (case A: hMppF >= hF, case B: hMppF < hF; lib/regchart.py) and the image is streamed
by the degrees of the fresh chart variables (lib/streamchart.py).  Recorded per slice-case: image terms, negative
coefficients, and an exact identity image(X) = slice(chart(X)) * prod den^deg at a random point (plain Python,
lib/chartpt.py).  Then the slices must add up, at 3 points mod 2^61-1, to the condition's value computed from
builder 2 (numeric characteristic polynomial mod p) -- so the charted polynomial is the right one.
PASS iff every slice-case has no negative coefficient, the point identities hold, the slice sum agrees, and the image
term counts equal the recorded ones (expected/fb_charts.json).
usage: python3 -I fb_charts.py COND [--plant flip|drop] [--first N] [--no-chart] [--impl2]
  --impl2    : the second implementation of the charts (lib/chart2.py: last substitution first, Horner steps, pieces
               by the degrees of sig and v); the image term counts must equal the recorded counts of the first
  --first N  : chart only the N smallest slices (used by the planted controls)
  --no-chart : skip the charts, only the slice-sum check (used by the planted controls)
  flip: the largest coefficient of the smallest slice negated (must create negative coefficients)
  drop: the smallest slice left out (the slice sum must disagree)
"""
import sys, os, json, random
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
from lib import builder, builder2_modp as B2, conditions, runinfo as RI
from lib import streamchart as S, chartpt
IMPL2 = '--impl2' in sys.argv
if IMPL2:
    from lib import chart2 as C2
from lib.regchart import cx, NEW
P61 = 2 ** 61 - 1
cond = sys.argv[1]
plant = sys.argv[sys.argv.index('--plant') + 1] if '--plant' in sys.argv else None
exp = json.load(open(os.path.join(ROOT, 'expected', 'fb_charts.json')))[cond]
ctx, names, r, D = builder.build('DFC')
T = conditions.value(cond, r, D)
RI.log('%s: %d terms, %d negative' % (cond, len(T), sum(1 for c in T.coeffs() if c < 0)))
sl = {}
for e, c in T.to_dict().items():
    sl.setdefault((int(e[0]), int(e[1])), {})[tuple(int(x) for x in e)] = int(c)
del T
keys = sorted(sl, key=lambda k: len(sl[k]))
if plant == 'flip':
    d = sl[keys[0]]; e0 = max(d, key=d.get); d[e0] = -d[e0]
if plant == 'drop':
    del sl[keys[0]]; keys = keys[1:]
first = int(sys.argv[sys.argv.index('--first') + 1]) if '--first' in sys.argv else None
casetot = {'A': 0, 'B': 0}
ok = True; tot = 0; mism = []
for key in ([] if '--no-chart' in sys.argv else keys[:first] if first else keys):
    part = sl[key]
    p = cx.from_dict({e + (0, 0, 0, 0): c for e, c in part.items()})
    for case in 'AB':
        X = {nm: random.Random(77 + key[0] * 37 + key[1] + (case == 'B')).randrange(1, 1000) for nm in NEW}
        XV = [X[nm] for nm in NEW]
        acc = [0, 0, 0]          # point value, terms, negatives

        def report(k, n, ng, poly):
            mono = X['sig'] ** k[0] * (X['v'] ** k[1] if len(k) > 1 else 1) * (X['u'] ** k[2] if len(k) > 2 else 1)
            acc[0] = (acc[0] + int(poly(*XV)) * mono) % P61
            acc[1] += n; acc[2] += ng
        if IMPL2:
            C2.blocks(p, case, report); LST = C2.LAST
        else:
            (S.pieces_A if case == 'A' else S.pieces_B)(p, report); LST = S.LAST
        ident = acc[0] == chartpt.rhs(case, part, X, [LST['d1'], LST['d2'], LST['d3']])
        want = exp.get('%d_%d' % key, {}).get(case, {})
        casetot[case] += acc[1]
        good = ident and acc[2] == 0 and (('_total' in exp) or (acc[1] == want.get('n_out') and len(part) == want.get('n_in')))
        ok &= good; tot += acc[1]
        if not good:
            mism.append(['%d_%d' % key, case, acc[1], acc[2], ident])
        RI.log('slice %-6s case %s: n_in %7d image %10d negative %6d point identity %s %s' % (
            '%d_%d' % key, case, len(part), acc[1], acc[2], ident, '' if good else '<-- FAIL'))
# slice sum against builder 2
rng = random.Random(61); sum_ok = True
for _ in range(3):
    xs = [rng.randrange(1, P61) for _ in names]
    rv, Dv = B2.rD_mod('DFC', xs[:2], xs[2:], P61)
    want = conditions.value(cond, rv, Dv) % P61
    got = 0
    for key in keys:
        for e, c in sl[key].items():
            t = c % P61
            for x, k in zip(xs, e):
                if k:
                    t = t * pow(x, k, P61) % P61
            got = (got + t) % P61
    sum_ok &= got == want
RI.log('slices add up to the builder-2 value at 3 points mod 2^61-1:', sum_ok)
partial = first is not None or '--no-chart' in sys.argv
if partial:          # controls: judged on what was run (charted slices; or the slice sum alone)
    ok &= sum_ok
elif '_total' in exp:      # only the per-case image totals are recorded for this condition
    ok &= all(exp['_total'][c] == casetot[c] for c in 'AB') and sum_ok
    RI.log('image terms per case:', casetot, 'recorded:', exp['_total'])
else:
    ok &= len(keys) == len(exp) and sum_ok
RI.finish(ok, impl=2 if IMPL2 else 1, cond=cond, slices=len(keys), image_terms=tot, failed_slice_cases=mism[:10], slice_sum_ok=sum_ok, plant=plant)
