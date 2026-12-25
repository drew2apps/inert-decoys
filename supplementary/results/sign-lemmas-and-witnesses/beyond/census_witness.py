"""Theorem D on the census's exact two-steady-state witnesses (study `sign-lemmas-and-witnesses`): for every mass-action model with a stored
exact witness (k, x, x2), check both points are steady states, and at any saddle (p0 < 0) test each species X
(X in the support of a conservation law) for p0 r0 < 0, W > 0; exact Hopf witness for one firing X."""
import json, sys, os, math
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..', '..', 'decoy-criterion'))
import qlib
from thmD import from_extraction, mats, red, exact_witness
V = json.load(open(os.path.join(HERE, '..', '..', '..', 'data', 'verdicts.json')))
res = {}
for mid, e in sorted(V.items()):
    w = (e.get('structural') or {}).get('witness')
    if not w or 'x2' not in w: continue
    try:
        S, rx = from_extraction(mid)
    except Exception as ex:
        continue
    N, Y = mats(S, rx)
    k = [Fr(t) for t in w['k']]
    if len(k) != len(rx): res[mid] = 'k length mismatch'; continue
    out = []
    for key in ('x', 'x2'):
        x = [Fr(t) for t in w[key]]
        v = [k[j] * math.prod([x[s] ** Y[s][j] for s in range(len(S))]) for j in range(len(rx))]
        if not all(sum(N[a][b] * v[b] for b in range(len(rx))) == 0 for a in range(len(S))):
            out.append((key, 'not a steady state')); continue
        J = qlib.jac(N, Y, v, x); p = qlib.charpoly(J); cz, pr = red(p)
        rec = dict(pt=key, c=cz, p0_sign=(pr[0] > 0) - (pr[0] < 0))
        if pr[0] < 0:
            fired = []; tested = 0; wit = None
            for i, X in enumerate(S):
                r = qlib.charpoly(qlib.minor(J, i)); rz, rr = red(r)
                if rz != cz - 1: continue
                tested += 1
                W = pr[1] * rr[0] - pr[0] * rr[1]
                if pr[0] * rr[0] < 0 and W > 0:
                    fired.append(X)
                    if wit is None:
                        ww = exact_witness(S, rx, N, Y, v, x, J, p, r, X)
                        wit = {kk: ww.get(kk) for kk in ('ok', 'X', 'omega')}
                elif pr[0] * rr[0] < 0:
                    fired.append(X + '(W<=0)')
            rec.update(tested=tested, fired=fired, witness=wit)
        out.append(rec)
    res[mid] = out
    print(mid, out, flush=True)
json.dump(res, open(os.path.join(HERE, 'census_witness.json'), 'w'), indent=1)
