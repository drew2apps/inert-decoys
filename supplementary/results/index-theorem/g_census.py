"""Census switches: at every stored witness point with a conservation law and p0 < 0, for every conserved species X:
nR(p), nR(r_X), Theorem D route, exact Q2 decision at any frequency; for every firing X an explicit binder,
(l^2+w^2) | chi_ext from reactions, Re dl/dalpha sign, rest stable (arb-certified)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import json, math
from fractions import Fraction as Fr
import gfast, glib
V = json.load(open(os.path.join(glib.ROOT, 'data', 'verdicts.json')))
res = {}
for mid, e in sorted(V.items()):
    w = (e.get('structural') or {}).get('witness')
    if not w or 'x2' not in w: continue
    try: S, rx = glib.thmD.from_extraction(mid)
    except Exception: continue
    N, Y = glib.thmD.mats(S, rx); k = [Fr(t) for t in w['k']]
    if len(k) != len(rx): res[mid] = 'k length mismatch'; continue
    rows = []
    for key in ('x', 'x2'):
        x = [Fr(t) for t in w[key]]
        v = [k[j] * math.prod([x[s] ** Y[s][j] for s in range(len(S))]) for j in range(len(rx))]
        assert all(sum(N[a][b] * v[b] for b in range(len(rx))) == 0 for a in range(len(S)))
        a = gfast.analyse(S, N, Y, x, v)
        if a['cl'] == 0: rows.append(dict(pt=key, cl=0)); continue
        nP = gfast.n_rhp(a['P']); row = dict(pt=key, cl=a['cl'], nP=nP, per={})
        if nP == 0: rows.append(row); continue
        J = gfast.jac(N, Y, v, x)
        for X, q in a['per'].items():
            i = S.index(X)
            _, R = gfast.strip_low(gfast.cpoly([[c for b, c in enumerate(r) if b != i] for kk, r in enumerate(J) if kk != i]))
            nR = gfast.n_rhp(R); d = dict(nR=nR, thmD=q['thmD'], fires=q['fires'])
            if q['fires']:
                ee = gfast.end_to_end(S, (N, Y), x, v, X, q['w'], a['P'], R)
                tr, st = gfast.transversal_rest(a['P'], R, ee['alpha'], ee['beta'], q['w'])
                d.update(div=ee['div'], transversal=tr != 0, rest_stable=st, w=str(q['w']))
            row['per'][X] = d
        rows.append(row)
    res[mid] = rows
    sad = [r for r in rows if r.get('nP', 0) >= 1]
    for r in sad:
        f = [X for X, d in r['per'].items() if d['fires']]
        forced = [X for X, d in r['per'].items() if d['nR'] - r['nP'] not in (0, 1)]
        good = [X for X, d in r['per'].items() if d['fires'] and d['div'] and d['transversal'] and d['rest_stable']]
        print(mid, r['pt'], 'nP', r['nP'], 'conserved', len(r['per']), 'fire', len(f), 'forced', len(forced), 'Hopf(rest stable, transversal)', len(good), 'K1ok', set(forced) <= set(f))
    if not sad: print(mid, 'no unstable stored point', [r.get('cl') for r in rows])
json.dump(res, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'census_full.json'), 'w'), indent=1)
