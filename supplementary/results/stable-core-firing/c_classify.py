"""For each exact stable-core witness: exact b6, d6 (h_X-free parts at the witness state), fold value t_f = -b6/d6,
h_X, sign of N2 (side of the double-zero Hopf branch), and a6 > 0 (core not a saddle)."""
import sys, json
from fractions import Fraction as Fr
sys.path.insert(0, '../decoy-criterion'); import qlib
from c_exact import core
for fn in sys.argv[1:]:
    _d = json.load(open(fn)); _d = _d if isinstance(_d, list) else [_d]
    for it in _d:
        w = it['witness']; net, X = w['net'], w['X']
        sp, rx, cyc = qlib.NETS[net]; n = len(sp); i = sp.index(X)
        x = [Fr(v) for v in w['x'][:n]]
        # recover cycle weights c from fluxes: c_j = v of first reaction in mode j (modes disjoint)
        k = [Fr(v) for v in w['k'][:len(rx)]]
        N, Y = qlib.matrices(sp, rx)
        v = [k[r] * eval_prod for r, eval_prod in enumerate([1] * len(rx))]
        v = []
        for r in range(len(rx)):
            pr = k[r]
            for s in range(n):
                pr *= x[s] ** Y[s][r]
            v.append(pr)
        c = [v[next(r for r in mode if all(r not in o for o in cyc if o is not mode))] for mode in cyc]
        def coeffs_at(hX):
            xx = list(x); xx[i] = 1 / hX
            J, p, r, pr_, rr = core(net, X, xx, c)
            return pr_[::-1]       # high -> low: [1, a1..a6]
        hX = 1 / x[i]
        # a_k affine in h_X: b = a(h->0) via two evaluations
        a1, a2 = coeffs_at(hX), coeffs_at(2 * hX)
        d = [(q - p) / hX for p, q in zip(a1, a2)]
        b = [p - hX * dd for p, dd in zip(a1, d)]
        b6, d6, b5, d5, b4, d4 = b[6], d[6], b[5], d[5], b[4], d[4]
        N2 = b6 * b4 * d6 - b6 * b6 * d4 + b6 * b5 * d5 - d6 * b5 ** 2
        tf = -b6 / d6 if d6 != 0 else None
        print(fn.split('/')[-1], X, 'b6>0', b6 > 0, 'd6<0', d6 < 0, 'N2<0', N2 < 0, 'hX/t_f = %.4f' % (float(hX / tf) if tf and tf > 0 else float('nan')), 'a6>0', a1[6] > 0, 'omega', w['omega'])
