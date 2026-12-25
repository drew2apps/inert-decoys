"""Random survey of decoy double-zero (BT) points via Theorem D (study `sign-lemmas-and-witnesses`): exact BT coefficients a, b, the
other eigenvalues at BT, and l1 at a nearby Hopf point. Usage: python3 -I bt_survey.py NET nwanted seed"""
import json, sys, os, math, random
from fractions import Fraction as Fr
import sympy as sp, mpmath as mp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'decoy-criterion'))
import qlib
from bt import build, bt
from hopf_l1 import ext_point, l1_at
net, nwant, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
random.seed(seed)
sp0, rx0, cyc = qlib.NETS[net]
N, Y = qlib.matrices(sp0, rx0)
rnd = lambda: Fr(2) ** random.randint(-4, 4) * Fr(random.randint(1, 7), random.randint(1, 7))
out = []; tries = 0
species_try = ['MpE', 'MpF', 'M', 'Mp', 'Mpp', 'E', 'F']
while len(out) < nwant and tries < 4000:
    tries += 1
    x = [rnd() for _ in sp0]; c = [rnd() for _ in cyc]
    v = qlib.fluxes(cyc, c, len(rx0))
    J = qlib.jac(N, Y, v, x)
    p = qlib.charpoly(J)
    cz = next(i for i, a in enumerate(p) if a != 0); pr = p[cz:]
    if pr[0] * pr[-1] >= 0: continue          # want a saddle: reduced det of opposite sign to leading coeff (=1)
    X = species_try[len(out) % len(species_try)]
    r = qlib.charpoly(qlib.minor(J, sp0.index(X)))
    rz = next(i for i, a in enumerate(r) if a != 0); rr = r[rz:]
    if rz != cz - 1: continue
    p0, p1, r0, r1 = pr[0], pr[1], rr[0], rr[1]
    W = p1 * r0 - p0 * r1
    if not (p0 * r0 < 0 and W > 0): continue
    alpha0, beta0 = p0 * p0 / W, -p0 * r0 / W
    k = [v[j] / math.prod([x[s] ** Y[s][j] for s in range(len(sp0))]) for j in range(len(rx0))]
    s2, r2, k2, x2 = ext_point(sp0, rx0, k, x, X, alpha0, beta0)
    d = build(s2, r2, k2, x2)
    try:
        a, b, oth = bt(d)
    except AssertionError as ex:
        print('BT check failed', X, ex); continue
    roots = [complex(z) for z in sp.Poly(oth).nroots()]
    oc = [Fr(int(cf.p), int(cf.q)) for cf in sp.Poly(oth, sp.Symbol('l')).all_coeffs()[::-1]]
    hur = all(h > 0 for h in qlib.hurwitz_minors(oc)) and all(cf > 0 for cf in oc)
    # nearby Hopf point, w small
    wq = None
    for wq_ in [Fr(1, 10 ** e) for e in range(2, 7)]:
        re_, im_ = qlib.phi(p, r, wq_)
        if re_ < 0 and im_ > 0: wq = wq_; break
    l1 = None; l1b = None
    if wq is not None:
        def l1w(ww):
            re_, im_ = qlib.phi(p, r, ww)
            if not (re_ < 0 and im_ > 0): return None
            be = ww * (-re_) / im_; al = im_ * (be * be + ww * ww) / ww
            s3, r3, k3, x3 = ext_point(sp0, rx0, k, x, X, al, be)
            return float(l1_at(s3, r3, k3, x3)[1])
        l1 = l1w(wq); l1b = l1w(wq / 100)
    rec = dict(net=net, X=X, x=[str(e) for e in x], c=[str(e) for e in c], alpha0=str(alpha0), beta0=str(beta0),
               a=str(a), b=str(b), sign_ab=int(sp.sign(a * b)), others_max_re=max(z.real for z in roots), others_hurwitz_exact=hur, hopf_w=str(wq), l1=l1, l1_w_over_100=l1b)
    out.append(rec)
    print('%s X=%-4s a=%+.3e b=%+.3e sign(ab)=%+d  others Hurwitz %s  l1(w=%s)=%.3g  l1(w/100)=%s' % (net, X, float(a), float(b), rec['sign_ab'], hur, wq, l1 if l1 is not None else float('nan'), ('%.3g' % l1b) if l1b is not None else None), flush=True)
json.dump(out, open('bt_survey_%s_%d.json' % (net, seed), 'w'), indent=1)
print('tries', tries)
