# Progress of a worker.py run directory: slices done by method and t-degree, CPU used, estimate for the rest.
import sys, os, json, gzip, collections
OUT = sys.argv[1]; meta = json.load(open(os.path.join(OUT, 'meta.json')))
by_t = collections.defaultdict(lambda: [0, 0.0]); how = collections.Counter(); fails = []
for f in os.listdir(OUT):
    if not f.endswith('.json.gz'): continue
    try: r = json.load(gzip.open(os.path.join(OUT, f), 'rt'))
    except Exception: continue
    t = r['key'][0]; by_t[t][0] += 1; by_t[t][1] += (r.get('t_slice') or 0) + (r.get('t_cert') or 0)
    how[r.get('how')] += 1
    if str(r.get('how')).startswith('FAILED'): fails.append(r['key'])
# targets per t (recomputed cheaply from the key list in the claims is not available; use the slicer)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gslicer import Slicer
tot = collections.Counter(k[0] for k in Slicer(meta['NET'], meta['CH']).targets())
rest = 0.0
for t in sorted(tot):
    n, s = by_t[t]; mean = s / n if n else float('nan')
    print(f't^{t}: done {n} of {tot[t]}, mean {mean:.2f} s/slice')
    if n: rest += (tot[t] - n) * mean
print('methods', dict(how)); print('FAILED keys', fails[:20])
print(f'done {sum(v[0] for v in by_t.values())} of {meta["targets"]}; estimated remaining {rest/3600:.1f} core-hours (t-classes with no sample excluded)')
