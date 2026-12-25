"""Survey: for random positive steady states of a network, every species X in a conservation law:
nR(p), nR(r_X) (certified), fires (exact Q2 decision), Theorem D route. Kill test K1 (argument-principle theorem):
nR(r)-nR(p) not in {0,1} => fires. Usage: python3 -I g_survey.py NAME nsamp seed span"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import json, random, time
import numpy as np
from fractions import Fraction as Fr
import gfast, glib
name, ns, seed, span = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
S, rx = glib.network(name); N, Y = glib.thmD.mats(S, rx)
rng = np.random.default_rng(seed); rr = random.Random(seed)
draw = glib.thmD.flux_sampler(N, rng)
rec = []; K1 = []; nosave = []; t0 = time.time()
for it in range(ns):
    v = draw()
    if v is None: continue
    x = glib.randx(S, rr, span)
    a = gfast.analyse(S, N, Y, x, v)
    if a['cl'] == 0: break
    try: nP = gfast.n_rhp(a['P'])
    except RuntimeError: continue
    row = dict(nP=nP, saddle=bool(a['saddle']), per={})
    J = gfast.jac(N, Y, v, x)
    for X, e in a['per'].items():
        i = S.index(X)
        _, R = gfast.strip_low(gfast.cpoly([[c for b, c in enumerate(r_) if b != i] for k, r_ in enumerate(J) if k != i]))
        try: nR = gfast.n_rhp(R)
        except RuntimeError: nR = None
        row['per'][X] = (nR, bool(e['fires']), bool(e['thmD']))
        if nR is not None and (nR - nP) not in (0, 1) and not e['fires']:
            K1.append(dict(X=X, x=[str(q) for q in x], v=[str(q) for q in v], nP=nP, nR=nR))
    if nP >= 1 and not any(f for (_, f, _) in row['per'].values()):
        nosave.append(dict(x=[str(q) for q in x], v=[str(q) for q in v], nP=nP, per=row['per']))
    rec.append(row)
# summaries
from collections import Counter
bycase = Counter(); expl = Counter()
for row in rec:
    for X, (nR, f, d) in row['per'].items():
        if nR is None: continue
        bycase[(row['nP'], nR - row['nP'], f)] += 1
sad = [r for r in rec if r['nP'] >= 1]
out = dict(name=name, seed=seed, span=span, states=len(rec), unstable_states=len(sad),
           unstable_some_fire=sum(1 for r in sad if any(f for (_, f, _) in r['per'].values())),
           unstable_some_fire_argument=sum(1 for r in sad if any(nR is not None and nR - r['nP'] not in (0, 1) for (nR, _, _) in r['per'].values())),
           unstable_some_thmD=sum(1 for r in sad if any(d for (_, _, d) in r['per'].values())),
           stable_some_fire=sum(1 for r in rec if r['nP'] == 0 and any(f for (_, f, _) in r['per'].values())),
           K1_violations=K1, no_fire_unstable=nosave[:5], n_no_fire_unstable=len(nosave),
           table={'nP=%d dR=%+d fires=%s' % k: c for k, c in sorted(bycase.items())}, secs=round(time.time() - t0, 1))
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'survey_%s_s%d_sp%d.json' % (name, seed, span)), 'w'), indent=1)
print(json.dumps({k: v for k, v in out.items() if k not in ('no_fire_unstable', 'K1_violations', 'table')}), 'K1', len(K1))
print(json.dumps(out['table']))
