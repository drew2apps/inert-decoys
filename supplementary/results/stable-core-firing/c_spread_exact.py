"""Exact verification of the low-spread stable-core witness from spread_NET_X.json."""
import sys, json, math, numpy as np
from fractions import Fraction as Fr
sys.path.insert(0, '../decoy-criterion'); import qlib, q_run
from c_exact import core
net, X, den = sys.argv[1], sys.argv[2], int(sys.argv[3])
d = json.load(open('spread_%s_%s.json' % (net, X))); y = d['best'][1]
sp_, rx, cyc = qlib.NETS[net]; n = len(sp_)
x = [Fr(2 ** t).limit_denominator(den) for t in y[:n]]; c = [Fr(2 ** t).limit_denominator(den) for t in y[n:]]
J, p, r, pr, rr = core(net, X, x, c)
st = all(e > 0 for e in qlib.hurwitz_minors(pr)) and all(e > 0 for e in pr)
best = None
for w in np.geomspace(1e-5, 1e4, 6000):
    re, im = qlib.phi([float(e) for e in p], [float(e) for e in r], w)
    mg = min(-re, im) / abs(complex(re, im))
    if best is None or mg > best[0]: best = (mg, w)
res = None
for dd in (4, 16, 64, 256, 4096, 65536, 10 ** 6, 10 ** 8):
    wq = Fr(best[1]).limit_denominator(dd)
    if wq > 0:
        res = q_run.verify(net, X, x, c, wq)
        if res and res['ok']: break
        res = None
lx = [math.log2(float(e)) for e in x]; lc = [math.log2(float(e)) for e in c]
print(net, X, 'core stable', st, 'float margin %.4g' % best[0], 'exact witness', bool(res),
      'conc ratio %.2f' % 2 ** (max(lx) - min(lx)), 'flux ratio %.2f' % 2 ** (max(lc) - min(lc)))
if res:
    json.dump([dict(witness=res, note='low-spread stable-core witness', conc_ratio=2 ** (max(lx) - min(lx)), flux_ratio=2 ** (max(lc) - min(lc)))],
              open('cex_lowspread_%s_%s.json' % (net, X), 'w'), indent=1)
    print('omega', res['omega'], 'x', [str(e) for e in x], 'c', [str(e) for e in c], 'Z bound fraction %.4f' % res['Z_bound_fraction'])
