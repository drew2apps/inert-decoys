"""check `sign-lemmas-and-witnesses` H5 driver: census two-steady-state witnesses (all 32 stored), Markevich published-constants witness."""
import json, sys, os, ast
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_beyond import *
V = json.load(open(DATA + 'verdicts.json')); H = '../../results/sign-lemmas-and-witnesses/beyond/'
lane = json.load(open(H + 'census_witness.json'))
summary = {}
for mid, e in sorted(V.items()):
    w = (e.get('structural') or {}).get('witness')
    if not w or 'x2' not in w: continue
    S, N, Y, k0 = load(mid)
    kk = w['k'] if isinstance(w['k'], list) else ast.literal_eval(w['k'])
    if len(kk) != len(k0): summary[mid] = 'k length %d vs %d reactions' % (len(kk), len(k0)); print(mid, summary[mid]); continue
    k = [Fr(t) for t in kk]; nl = laws(N); rec = dict(laws=nl, pts=[])
    for key in ('x', 'x2'):
        x = [Fr(t) for t in w[key]]; v = fluxes(N, Y, k, x)
        if not all(sum(N[a][b] * v[b] for b in range(len(v))) == 0 for a in range(len(S))): rec['pts'].append('not steady'); continue
        J = jac(N, Y, v, x); p = charpoly(J); cz = nz(p); pr = p[cz:]
        pt = dict(pt=key, zero_mult=cz, p0_neg=pr[0] < 0)
        if pr[0] < 0:
            fired = []
            for i, X in enumerate(S):
                r = charpoly(minor(J, i)); rz = nz(r)
                if rz != cz - 1: continue
                rr = r[rz:]; Wv = pr[1] * rr[0] - pr[0] * rr[1]
                if pr[0] * rr[0] < 0 and Wv > 0: fired.append(X)
            pt['fired'] = fired
            lw = [q for q in lane.get(mid, []) if isinstance(q, dict) and q['pt'] == key]
            lx = (lw[0].get('witness') or {}).get('X') if lw else None
            pt['lane_fired_same'] = bool(lw) and sorted(lw[0].get('fired', [])) == sorted(fired)
            if lx:
                wt = witness(S, N, Y, k, x, lx)
                pt['witness'] = {a: (str(b) if isinstance(b, Fr) else b) for a, b in wt.items() if a not in ('alpha', 'beta', 'p0', 'r0', 'W')}
        rec['pts'].append(pt)
    summary[mid] = rec; print(mid, json.dumps(rec), flush=True)
# Markevich at the published constants, study's state, decoy on M_MKP3
S, N, Y, k = load('BIOMD0000000026'); pw = json.load(open(H + 'pub26.json'))['witness_M_MKP3']
x = [Fr(t) for t in pw['x']]
print('published k used:', [str(e) for e in k][:4], '...; lane k equal:', [Fr(t) for t in pw['k']] == k)
wt = witness(S, N, Y, k, x, 'M_MKP3', ws=[Fr(pw['omega'])])
print('Markevich published + decoy on M_MKP3:', {a: (str(b) if isinstance(b, Fr) else b) for a, b in wt.items() if a not in ('alpha', 'beta')})
summary['pub26_M_MKP3'] = {a: (str(b) if isinstance(b, Fr) else b) for a, b in wt.items()}
json.dump(summary, open('h5_census.json', 'w'), indent=1)
