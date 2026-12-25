"""Local statement L(X): b6 > 0 and d6 < 0 => N2 >= 0 (Hopf branch from the double-zero point lies on the saddle side).
Certificate: nonneg combination of {-N2, b6, -d6, products} with all coefficients <= 0."""
import sys, time, json, numpy as np
import c_polys, c_lp
net, X, deg = sys.argv[1], sys.argv[2], int(sys.argv[3])
P = c_polys.polys(net, X); S = P['S']; ctx = S['ctx']; nv = ctx.nvars(); m = P['m']
b6, d6, N2 = P['b'][m], P['d'][m], P['N2']
gens = [-N2, -N2 * b6, -N2 * (-d6), b6, -d6, b6 * (-d6), -N2 * b6 * (-d6)]
names = ['-N2', '-N2*b6', 'N2*d6', 'b6', '-d6', '-b6*d6', 'N2*b6*d6']
allowed = [k for k in range(nv) if k != P['i'] and k != nv - 1]
for d in range(0, deg + 1):
    t = time.time()
    M = c_lp.monos(nv, d, allowed)
    res, labels, nrow, ncol = c_lp.search(gens, [M] * len(gens), nv)
    print(net, X, 'deg', d, 'rows', nrow, 'cols', ncol, res.status, res.message[:50], round(time.time() - t, 1), flush=True)
    if res.status == 0:
        used = [(names[labels[k][0]], labels[k][1], float(v)) for k, v in enumerate(res.x) if v > 1e-9]
        print('  support', len(used), used[:10])
        json.dump(dict(net=net, X=X, deg=d, used=used), open(f'lp_n2_{net}_{X}.json', 'w'))
        break
