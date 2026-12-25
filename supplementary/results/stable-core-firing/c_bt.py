"""Targeted: states with b6>0, d6<0, N2<0 (Hopf branch leaves the double-zero point on the STABLE side), then an exact
stable-core witness at low frequency with power-of-2 data."""
import sys, json, numpy as np, c_polys
from fractions import Fraction as Fr
sys.path.insert(0, '../decoy-criterion'); import qlib, q_run
from c_exact import core
net, X, NS, seed, span, maxw = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
P = c_polys.polys(net, X); S = P['S']; nv = S['ctx'].nvars(); m = P['m']; i = P['i']; n = S['n']; nc = len(S['C'])
def comp(f): return np.array(f.monoms(), float).reshape(-1, nv), np.array([int(c) for c in f.coeffs()], float)
fs = dict(N2=comp(P['N2']), b6=comp(P['b'][m]), d6=comp(P['d'][m]))
rng = np.random.default_rng(seed); good = []; nfound = 0
for ch in range(NS // 4000):
    E2 = rng.integers(-span, span + 1, size=(4000, nv)); E2[:, i] = 0; E2[:, -1] = 0
    lg = np.log(2.0) * E2
    ev = {k: (np.exp(lg @ E.T) * C).sum(1) for k, (E, C) in fs.items()}
    for s in np.nonzero((ev['b6'] > 0) & (ev['d6'] < 0) & (ev['N2'] < 0))[0]:
        nfound += 1
        tf = -ev['b6'][s] / ev['d6'][s]
        # float root locus: deepest Q2 point
        hh0 = [2.0 ** int(e) for e in E2[s, :n]]; cc0 = [2.0 ** int(e) for e in E2[s, n:n + nc]]
        def zeta(w, hh0=hh0, cc0=cc0):
            x0 = [Fr(1) / Fr(v) for v in hh0]; x0[i] = Fr(1)
            return None
        W = np.geomspace(1e-8, 1e3, 6000); lam = 1j * W
        vals = {}
        for key, lst in (('b', P['b']), ('d', P['d'])):
            arr = []
            for f in lst[1:]:
                E_, C_ = comp(f); arr.append((np.exp(lg[s] @ E_.T) * C_).sum() if len(C_) else 0.0)
            vals[key] = arr
        Rw = lam ** m + sum(vals['b'][k - 1] * lam ** (m - k) for k in range(1, m + 1))
        Dw = sum(vals['d'][k - 1] * lam ** (m - k) for k in range(1, m + 1))
        z = Dw / Rw; q2 = (z.real < 0) & (z.imag > 0)
        if not q2.any(): continue
        zmin = z.real[q2].min(); tH = -1 / zmin
        if not tH < tf: continue
        cands = [Fr((tH + tf) / 2).limit_denominator(10 ** d) for d in (2, 4, 6, 9, 12)]
        for t in cands:
            if not (tH < float(t) < tf): continue
            h = [Fr(2) ** int(e) for e in E2[s, :n]]; h[i] = t
            c = [Fr(2) ** int(e) for e in E2[s, n:n + nc]]
            x = [1 / hh for hh in h]
            J, p, r, pr, rr = core(net, X, x, c)
            Hm = qlib.hurwitz_minors(pr)
            if not (all(e > 0 for e in Hm) and all(e > 0 for e in pr)): continue
            best = None
            for w in np.geomspace(1e-7, 1e3, 4000):
                re, im = qlib.phi([float(e) for e in p], [float(e) for e in r], w)
                mg = min(-re, im) / abs(complex(re, im))
                if best is None or mg > best[0]: best = (mg, w)
            if best[0] <= 0: continue
            for den in (4, 16, 64, 256, 1024, 4096, 65536, 10**6, 10**8):
                wq = Fr(best[1]).limit_denominator(den)
                if wq <= 0: continue
                wi = q_run.verify(net, X, x, c, wq)
                if wi and wi['ok']:
                    good.append(dict(E=E2[s].tolist(), hX=str(t), core_a6=str(pr[0]), witness=wi, margin=best[0]))
                    print('EXACT stable-core witness', X, 'hX=%s' % t, 'tf=%.4g' % tf, 'omega', wi['omega'], 'margin %.3g' % best[0], 'Zbound %.5f' % wi['Z_bound_fraction'], flush=True)
                    break
            break
        if len(good) >= maxw: break
    if len(good) >= maxw: break
print(net, X, 'states with N2<0 (b6>0,d6<0):', nfound, 'exact witnesses:', len(good))
json.dump(good, open(f'cex_bt_{net}_{X}.json', 'w'), indent=1)
