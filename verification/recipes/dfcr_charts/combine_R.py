# DFC_R combine: PASS iff every d0-slice of the manifest is charted in both cases, n_in matches, final negatives 0
# (after expansion of pieces with a negative coefficient), the point identity holds, and the slices' values at 3 points
# mod 2^61-1 add up to the condition's value computed from r_k, D_k (rD_R_b.json, b-variables) by its formula.
# usage: python3 -I combine_R.py NAME [--drop d0]
import sys, os, json, random
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); sys.path.insert(0, ROOT)
from lib import jstore
WORK = os.environ.get('RECIPE_WORK', os.path.join(ROOT, 'out', 'dfcr_charts')); os.chdir(WORK)
P61 = 2 ** 61 - 1
PTS = [[random.Random(2000 + i).randrange(1, P61) for _ in range(14)] for i in range(3)]   # as in runR.py
def evd(d, x):
    s = 0
    for e, c in d.items():
        t = int(c) % P61
        for xi, k in zip(x, e):
            if k: t = t * pow(xi, int(k), P61) % P61
        s = (s + t) % P61
    return s
name = sys.argv[1]; drop = int(sys.argv[sys.argv.index('--drop') + 1]) if '--drop' in sys.argv else None
RD = jstore.load('rD_R_b.json')
def value(pt):
    r = [evd(x, pt) for x in RD['r']]; D = [evd(x, pt) for x in RD['D']]; E = -D[6]; Ea = [E * r[k] + r[6] * D[k] for k in range(7)]
    r1, r2, r3, r4, r5, r6 = r[1:7]; N0 = r1 * r2 * r5 - r3 * r5 - r1 * r1 * r6; D3 = r1 * r2 * r3 - r3 * r3 - r1 * r1 * r4 + r1 * r5
    K0 = r1 ** 2 * r6 - r1 * r2 * r5 + r3 * r5; EKc = r1 * (Ea[5] * r5 - Ea[4] * r6) - r5 * (Ea[1] * r5 - Ea[4] * r2)
    v = {'Wz': (E * r2 + r6 * D[2]) * K0 + D3 * (E * r4 + r6 * D[4]),
         'H2rp': (D[3] * r1 - D[1] * r3) * r3 * (r3 * r3 - 3 * r1 * r5) - r1 * (D[5] * r1 - D[1] * r5) * (r3 * r3 - 2 * r1 * r5),
         'FBZ0': Ea[5] * (r4 * r5 - r3 * r6) - Ea[3] * r5 * r6, 'FBKc': EKc,
         'N2Y': E * (r5 * r5 - r4 * r6) + r6 * (r5 * D[5] - r6 * D[4]),
         'N5a': E * r2 * (2 * r2 * r2 - 9 * r4) + r6 * (2 * D[2] * r2 * r2 - 3 * D[2] * r4 - 6 * r2 * D[4]),
         'FBKm1': D3 * (r5 * (Ea[4] * r4 - Ea[3] * r5) + r3 * (Ea[5] * r5 - Ea[4] * r6)) - N0 * EKc,
         'R9psi3': -(r3 * Ea[2] + E * r1 * r4 - r1 * r3 * Ea[1]), 'R9s4': Ea[1] * r1 - Ea[2] - E * r2,
         'R9a2q': Ea[2] * (r1 * r2 - r3) - 2 * E * (r1 * r4 - r5),
         'R10U3': r1 * r1 * Ea[1] - E * (r1 * r2 - r3),
         'R10un': -r3 * (r1 * r4 - r5) ** 2 + r1 * r4 * (r1 * r4 - r5) * (r1 * r2 - r3) - r1 * r6 * (r1 * r2 - r3) ** 2,
         'R10s1': Ea[4] * r4 + Ea[2] * r6 - Ea[5] * r3 - Ea[3] * r5,
         'R10lq': (Ea[1] * Ea[4] - E * Ea[5]) * (r1 * r2 - r3) - (Ea[1] * Ea[2] - E * Ea[3]) * (r1 * r4 - r5)}[name]
    return v % P61
full = [value(pt) for pt in PTS]
man = json.load(open('R_%s/MANIFEST.json' % name)); keys = sorted(int(k) for k in man)
if drop is not None: print('planted: dropping d0 =', drop); keys.remove(drop)
recs = {(r['case'], r['d0']): r for r in map(json.loads, open('results_R.jsonl')) if r['name'] == name}
bad = []; tot = [0, 0, 0]; agg = dict(image=0, pieces_neg=0, expanded=0, final_neg=0, sec=0.0, rss=0.0)
for k in keys:
    for case in 'AB':
        r = recs.get((case, k))
        if r is None: bad.append(('missing', k, case)); continue
        if r['n_in'] != man[str(k)]: bad.append(('n_in', k, case))
        if r['final_neg']: bad.append(('final negative', k, case, r['final_neg']))
        if r['point_identity'] is not True: bad.append(('identity', k, case))
        for f in ('image', 'pieces_neg', 'expanded', 'final_neg'): agg[f] += r[f]
        agg['sec'] += r['sec']; agg['rss'] = max(agg['rss'], r['maxrss_gb'])
    if ('A', k) in recs: tot = [(a + b) % P61 for a, b in zip(tot, recs[('A', k)]['vals'])]
if tot != full: bad.append(('point-sum mismatch',))
print(name, 'd0-slices', len(man), 'used', len(keys), '; image terms', agg['image'], '; pieces with a negative', agg['pieces_neg'],
      '; expanded terms', agg['expanded'], '; final negatives', agg['final_neg'], '; sum of slice values == whole value:', tot == full,
      '; %.2f core-h, max rss %.2f GB' % (agg['sec'] / 3600, agg['rss']))
for b in bad[:20]: print(' ', b)
print('PASS' if not bad else 'FAIL: %d problems' % len(bad)); sys.exit(0 if not bad else 1)
