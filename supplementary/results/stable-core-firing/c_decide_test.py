"""Exact decision on random power-of-2 states: tabulate (core stable?, r0 sign) x fires, per species."""
import sys, random, json
from fractions import Fraction as Fr
import c_decide as cd, qlib
net, NS, seed, span = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
sp_, rx, cyc = qlib.NETS[net]; rnd = random.Random(seed)
tab = {}
for s in range(NS):
    x = [Fr(2) ** rnd.randint(-span, span) for _ in sp_]; c = [Fr(2) ** rnd.randint(-span, span) for _ in cyc]
    for X in sp_:
        r = cd.fires(net, X, x, c)
        key = (X, 'stable' if r['core_stable'] else 'saddle', 'r0>0' if Fr(r['r0']) > 0 else 'r0<=0')
        t = tab.setdefault(key, [0, 0]); t[0] += 1; t[1] += r['fires']
for k in sorted(tab): print(net, k, 'states', tab[k][0], 'fire', tab[k][1])
json.dump({' '.join(k): v for k, v in tab.items()}, open('decide_%s_%d_%d.json' % (net, seed, span), 'w'), indent=1)
