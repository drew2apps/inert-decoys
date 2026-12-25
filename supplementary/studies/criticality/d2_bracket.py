"""Exact bracket of the nearest count change along the linear-fold direction of d2_local.py.
For each positive published state: k(t) = k_pub * exp(t * u), u = unit gradient of mu (d2_local dlin_dir);
exact (msolve) counts at t = +-tau for a grid of tau, then bisection (6 steps) on the first tau where n_pos changes.
usage: MSPREC=256 python3 -I d2_bracket.py extraction.json local.json out.json ID[,ID...]"""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import d2_sample as D
from fractions import Fraction as Fr

def kt(kp, nzi, d, t):
    kv = list(kp)
    for j, i in enumerate(nzi): kv[i] = D.rat(float(kp[i]) * math.exp(t * d[j]))
    return kv

X = json.load(open(sys.argv[1])); L = json.load(open(sys.argv[2])); out = {}
for mid in sys.argv[4].split(','):
    m = X[mid]; kp = [Fr(r['k']) for r in m['reactions']]; nzi = [i for i, k in enumerate(kp) if k != 0]
    c0 = D.count(m, kp); res = []
    for r in L[mid]:
        if r.get('status') != 'ok' or not r.get('dlin_dir'): continue
        d = r['dlin_dir']; rec = {'stable': r['stable'], 'dlin': r['dlin'], 'pub': c0, 'sides': {}}
        for sg in (1, -1):
            lo, hi, chi = 0.0, None, None
            for tau in [1e-6, 1e-4, 1e-3, 3e-3, 0.01, 0.03, 0.1, 0.3, 1.0, 3.0]:
                c = D.count(m, kt(kp, nzi, d, sg * tau))
                if c[0] != 'ok' or c[3]: rec['sides'][sg] = {'ambiguous_at': tau, 'count': c}; break
                if c[2] != c0[2]: hi, chi = tau, c; break
                lo = tau
            else:
                rec['sides'][sg] = {'no_change_up_to': 3.0}; continue
            if sg in rec['sides']: continue
            for _ in range(6):
                mid_t = math.sqrt(lo * hi) if lo > 0 else hi / 10
                c = D.count(m, kt(kp, nzi, d, sg * mid_t))
                if c[0] != 'ok' or c[3]: break
                if c[2] != c0[2]: hi, chi = mid_t, c
                else: lo = mid_t
            rec['sides'][sg] = {'bracket': [lo, hi], 'count_after': chi}
        res.append(rec); print(mid[-4:], rec, flush=True)
    out[mid] = res; json.dump(out, open(sys.argv[3], 'w'))
