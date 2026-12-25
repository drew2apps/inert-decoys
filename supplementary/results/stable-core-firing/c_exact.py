"""Exact check of a candidate counterexample to D': fire (imaginary pair of NET + (X+Z<->XZ)) at a STABLE core state.
Uses study `decoy-criterion`'s verify (extended Jacobian built from the reactions)."""
import sys, json, os
from fractions import Fraction as Fr
import numpy as np
sys.path.insert(0, '../decoy-criterion')
import qlib, q_run

def core(net, X, x, c):
    sp, rx, cyc = qlib.NETS[net]; N, Y = qlib.matrices(sp, rx)
    v = qlib.fluxes(cyc, c, len(rx)); J = qlib.jac(N, Y, v, x)
    p = qlib.charpoly(J); i = sp.index(X); r = qlib.charpoly(qlib.minor(J, i))
    m = next(a for a, cf in enumerate(p) if cf != 0); pr = p[m:]
    mr = next(a for a, cf in enumerate(r) if cf != 0); rr = r[mr:]
    return J, p, r, pr, rr

def check(net, X, h, c, t, den=1000):
    sp = qlib.NETS[net][0]; i = sp.index(X)
    h = list(h); h[i] = t
    rat = lambda v: (Fr(v).limit_denominator(den) if Fr(v).limit_denominator(den) > 0 and abs(float(Fr(v).limit_denominator(den)) / v - 1) < 1e-3 else Fr(1, max(1, round(1 / v))) if v < 1 else Fr(round(v)))
    x = [Fr(1) / rat(hh) for hh in h]
    c = [rat(cc) for cc in c]
    assert all(e > 0 for e in x + c)
    J, p, r, pr, rr = core(net, X, x, c)
    Hm = qlib.hurwitz_minors(pr)
    stable = all(hh > 0 for hh in Hm) and all(cf > 0 for cf in pr)
    # scan omega in floats, refine rational
    Jf = np.array(J, float)
    best = None
    for wf in np.geomspace(1e-4, 1e3, 4000):
        re, im = qlib.phi([float(e) for e in p], [float(e) for e in r], wf)
        mg = min(-re, im) / abs(complex(re, im))
        if best is None or mg > best[0]:
            best = (mg, wf)
    res = dict(a6=str(pr[0]), r0=str(rr[0]), core_stable=stable, hurwitz=[str(e) for e in Hm], best_margin=best[0], w=best[1])
    if best[0] > 0:
        for d2 in (16, 256, 4096, 65536, 10**6):
            wq = Fr(best[1]).limit_denominator(d2)
            if wq <= 0: continue
            w = q_run.verify(net, X, x, c, wq)
            if w and w['ok']:
                res['witness'] = w; break
            if w: res['witness_fail'] = {k: w[k] for k in ('q1_exact', 'divisible', 'liu', 'transversality', 'eig_exact')}
    return res

if __name__ == '__main__':
    net, X, fn, idx = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
    cand = json.load(open(fn))[idx]
    sp, rx, cyc = qlib.NETS[net]; n = len(sp)
    L = cand['L']; h = L[:n]; c = L[n:n + len(cyc)]
    z, z0 = cand['zeta'], cand['z0']
    tH = -1 / z[0]; tf = -1 / z0 if z0 < 0 else float('inf')
    print('Hopf at h_X =', tH, ' fold at h_X =', tf)
    hiT = tf if np.isfinite(tf) else 3 * tH
    for t in [tH + f * (hiT - tH) for f in (0.3, 0.5, 0.7)]:
        r = check(net, X, h, c, t)
        wi = r.pop('witness', None)
        print('t=%.4f' % t, {k: r[k] for k in ('a6', 'r0', 'core_stable', 'best_margin', 'w')}, r.get('witness_fail'))
        if wi:
            print('  EXACT WITNESS: omega', wi['omega'], 'alpha', wi['alpha'], 'beta', wi['beta'], 'liu', wi['liu'], 'trans', wi['transversality'], 'bound frac', wi['Z_bound_fraction'])
            json.dump(dict(t=t, core=r, witness=wi), open(f'cex_{net}_{X}_{os.path.basename(fn)}_{idx}.json', 'w'), indent=1)
            break
