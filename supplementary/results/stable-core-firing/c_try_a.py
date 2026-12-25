"""Statement (a): b6 < 0 => not (K1 > 0 and G1 < 0) [for each X]. Generators -G1, K1, -b6 (+ products)."""
import sys, time, numpy as np
import c_polys, c_lp
net, X, deg = sys.argv[1], sys.argv[2], int(sys.argv[3])
P = c_polys.polys(net, X); S = P['S']; ctx = S['ctx']; nv = ctx.nvars(); m = P['m']
b6 = P['b'][m]
gens = [-P['G1'], P['K1'], -b6, (-P['G1']) * (-b6), P['K1'] * (-b6), (-P['G1']) * P['K1']]
names = ['-G1', 'K1', '-b6', 'G1*b6', '-K1*b6', '-G1*K1']
allowed = [k for k in range(nv) if k != P['i']]
for d in range(0, deg + 1):
    t = time.time()
    M = c_lp.monos(nv, d, allowed)
    res, labels, nrow, ncol = c_lp.search(gens, [M] * len(gens), nv)
    print(net, X, 'deg', d, 'rows', nrow, 'cols', ncol, res.status, res.message[:60], round(time.time() - t, 1), flush=True)
    if res.status == 0:
        used = [(names[labels[k][0]], labels[k][1], v) for k, v in enumerate(res.x) if v > 1e-9]
        print('  support', len(used), [u[0] for u in used][:20])
        break
