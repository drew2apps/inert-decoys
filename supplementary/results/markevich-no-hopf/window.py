"""check `markevich-no-hopf`: Kd(M-MKP3) window at E2 points A, B (and published constants) with own model + own classification.
For each scale w of h_6 (rebinding on-rate; off-rate h6 fixed): sample free (M, MAPKK, MKP3) log-uniformly over
+-4 decades around the certified point (or 1e-4..1e8 nM for published), then locally maximise
g = max over complex eigenvalues of Re(lambda)/|lambda| with Nelder-Mead from the 6 best samples.
'osc' = some state with exactly 2 eigenvalues in Re>0, complex pair. Prints Kd range where osc found.
usage: python3 -I window.py [nsamp]"""
import sys, os, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scipy.optimize import minimize
from rmodel import ss, Jred, kdict_to_vec, PAR, totals
from kpts import kpoint
NS = int(sys.argv[1]) if len(sys.argv) > 1 else 6000
rng = np.random.default_rng(23)

def classify(ev):
    re = ev.real; mag = np.maximum(np.abs(ev), 1e-300)
    rhp = re > 1e-10 * mag
    cpx = np.abs(ev.imag) > 1e-8 * mag
    nr = rhp.sum(-1); osc = (nr == 2) & ((rhp & cpx).sum(-1) == 2)
    g = np.where(cpx, re / mag, -np.inf).max(-1)
    return osc, g

def probe(d, center, span):
    k = kdict_to_vec(d)
    z = center + rng.uniform(-span, span, (NS, 3))
    x = ss(10 ** z[:, 0], 10 ** z[:, 1], 10 ** z[:, 2], d)
    ev = np.linalg.eigvals(Jred(x, k)); osc, g = classify(ev)
    n = int(osc.sum()); best = float(np.max(g))
    if n == 0:
        def obj(zz):
            if np.any(np.abs(zz - center) > span + 1): return 1.0
            xx = ss(*(10 ** zz), d); e = np.linalg.eigvals(Jred(xx, k)); o, gg = classify(e[None])
            return -gg[0]
        for i in np.argsort(-g)[:6]:
            r = minimize(obj, z[i], method='Nelder-Mead', options=dict(xatol=1e-4, fatol=1e-12, maxiter=600))
            xx = ss(*(10 ** r.x), d); e = np.linalg.eigvals(Jred(xx, k)); o, gg = classify(e[None])
            best = max(best, float(gg[0]))
            if o[0]: n = -1; break   # found only by optimisation
    return n, best

out = {}
cases = [('A', 'cert_pubtotals_026.json'), ('B', 'cert_near_026.json'), ('pub', None)]
for tag, fn in cases:
    if fn:
        ks, x0 = kpoint(fn); d = {kk: float(v) for kk, v in ks.items()}
        center = np.log10([x0[0], x0[3], x0[4]]); span = 4.0
    else:
        d = dict(PAR); center = np.array([2., 2., 2.]); span = 6.0
    ws = np.logspace(-3, 4, 36) if fn else np.logspace(-3, 7, 21)
    rows = []
    for w in ws:
        dd = dict(d); dd['h_6'] = d['h_6'] * w
        n, best = probe(dd, center, span)
        rows.append(dict(w=float(w), Kd=float(d['h6'] / dd['h_6']), n_osc=n, max_g=best))
    osc_kd = [r['Kd'] for r in rows if r['n_osc'] != 0]
    out[tag] = dict(rows=rows, Kd_fit=float(d['h6'] / d['h_6']), osc_Kd_range=[min(osc_kd), max(osc_kd)] if osc_kd else None)
    print(tag, 'Kd at point %.4g' % (d['h6'] / d['h_6']), 'osc Kd range', out[tag]['osc_Kd_range'],
          'counts', [r['n_osc'] for r in rows], flush=True)
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'window.json'), 'w'), indent=1)
