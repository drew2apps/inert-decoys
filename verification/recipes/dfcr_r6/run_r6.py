"""Delta5(r) > 0 on {r6 > 0} for DFC_R (r Hurwitz on R0^R, Thm. B.11): Delta5(r) in binding-flux variables
(1,416,470 terms), split exactly by d0 = deg c0 + deg b1 + deg b4 (kept by the expansion b -> c), each slice mapped
by the r6 chart hMppF = (A0 + w)/C1 (w in the variable slot 'v'); for every chart monomial its coefficient Q(c0, c1, b)
must be >= 0 on the cone c2..c5 >= 0: monomial domination (dominate.py) or, failing that, expansion in c0..c5 with
no negative coefficient (bcert.check_image / check_bucketed).
usage: python3 -I run_r6.py OUT.jsonl [D0,...] [--plant ctl]   (BUCKETS env: chart monomials held 1/K at a time)"""
import sys, os, json, time, resource
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from bcert import *
out = sys.argv[1]
only = set(int(x) for x in sys.argv[2].split(',')) if len(sys.argv) > 2 and not sys.argv[2].startswith('--') else None
plant = '--plant' in sys.argv
r1, r2, r3, r4, r5, r6 = r[1:7]
D2 = r1 * r2 - r3; D3 = r3 * D2 - r1 * r1 * r4 + r1 * r5
D4 = r4 * (D3 - r1 * r5) - r5 * (r2 * D2 - 2 * r1 * r4) - r5 * r5 + r1 * r6 * D2
B1 = r3 * D3 - r1 * r5 * D2 + r1 ** 3 * r6
D5 = r5 * D4 - r6 * B1
print('Delta5(r) in b-variables: %d terms, %d negative' % (len(D5), neg(D5)), flush=True)
sl = dslices(D5); del D5
print('d0 slices', sorted((k, len(v)) for k, v in sl.items()), flush=True)
done = set()
if os.path.exists(out):
    for l in open(out): done.add(json.loads(l)['d0'])
for d in sorted(sl, key=lambda k: len(sl[k])):
    if (only is not None and int(d) not in only) or int(d) in done:
        continue
    P = sl[d]
    if plant:
        dd = P.to_dict(); e0 = max(dd, key=lambda e: abs(dd[e])); dd[e0] = dd[e0] - 10 ** 30; P = cx.from_dict(dd)
    t = time.time(); K = int(os.environ.get('BUCKETS', '1')) if len(P) > 100000 else 1
    res = check_bucketed(P, 'R6', K) if K > 1 else check_image(chart_chunked(P, 'R6'))
    res = {k: int(v) for k, v in res.items()}
    rec = dict(d0=int(d), n_in=len(P), **res, sec=round(time.time() - t, 1), maxrss_gb=round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1048576, 2))
    open(out, 'a').write(json.dumps(rec) + '\n'); print(rec, flush=True)
    if plant:
        break
