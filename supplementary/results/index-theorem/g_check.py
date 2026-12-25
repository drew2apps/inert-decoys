import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import json, time
from fractions import Fraction as Fr
import gfast, glib
d = json.load(open(os.path.join(glib.ROOT, 'checks/sign-lemmas-and-witnesses/nsite3_nofire_saddle.json')))
S, rx = glib.network('nsite3'); N, Y = glib.thmD.mats(S, rx)
x = [Fr(e) for e in d['x']]; v = [Fr(e) for e in d['v']]
t = time.time(); a = gfast.analyse(S, N, Y, x, v); print('fast', time.time() - t, 's  cl', a['cl'], 'saddle', a['saddle'])
for X, e in a['per'].items():
    line = [X, 'r0>0' if e['r0'] > 0 else 'r0<=0', 'W>0' if e['W'] > 0 else 'W<=0', 'thmD', e['thmD'], 'fires', e['fires']]
    if e['fires']:
        Jm = None
        J = gfast.jac(N, Y, v, x); i = S.index(X)
        _, R = gfast.strip_low(gfast.cpoly([[c for b, c in enumerate(r) if b != i] for k, r in enumerate(J) if k != i]))
        ee = gfast.end_to_end(S, (N, Y), x, v, X, e['w'], a['P'], R)
        line += ['w~%.4g' % float(e['w']), 'e2e_div', ee['div'], 'zeros', ee['zeros']]
    print(*line)
