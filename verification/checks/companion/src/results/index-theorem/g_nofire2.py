import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import json
from fractions import Fraction as Fr
import gfast, glib
d = json.load(open(os.path.join(glib.ROOT, 'checks/sign-lemmas-and-witnesses/nsite3_nofire_saddle.json')))
S, rx = glib.network('nsite3'); N, Y = glib.thmD.mats(S, rx)
x = [Fr(e) for e in d['x']]; v = [Fr(e) for e in d['v']]
a = gfast.analyse(S, N, Y, x, v); J = gfast.jac(N, Y, v, x)
print('nR(p)=', gfast.n_rhp(a['P']))
out = {}
for X, e in a['per'].items():
    i = S.index(X); _, R = gfast.strip_low(gfast.cpoly([[c for b, c in enumerate(r) if b != i] for k, r in enumerate(J) if k != i]))
    nR = gfast.n_rhp(R); row = dict(nR=nR, r0pos=bool(e['r0'] > 0), Wpos=bool(e['W'] > 0), fires=bool(e['fires']))
    if e['fires']:
        ee = gfast.end_to_end(S, (N, Y), x, v, X, e['w'], a['P'], R)
        tr, st = gfast.transversal_rest(a['P'], R, ee['alpha'], ee['beta'], e['w'])
        row.update(w=str(e['w']), alpha=str(ee['alpha']), beta=str(ee['beta']), kon=str(ee['kon']), koff=str(ee['koff']), Ztot_free=str(ee['z']),
                   divides=ee['div'], re_dl_dalpha_sign=(1 if tr > 0 else -1 if tr < 0 else 0), rest_stable=st)
    out[X] = row; print(X, {k: v for k, v in row.items() if k not in ('w', 'alpha', 'beta', 'kon', 'koff', 'Ztot_free')})
json.dump(dict(source='nsite3_nofire_saddle.json', nRp=gfast.n_rhp(a['P']), per=out), open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'nofire_saddle_recheck.json'), 'w'), indent=1)
