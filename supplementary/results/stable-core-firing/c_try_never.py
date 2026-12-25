"""'Never fires' for species X: G1 >= 0 or K1 <= 0 everywhere. Certificate: a*G1 - b*K1 has all coefficients >= 0
(a, b nonneg-coefficient, not both 0). LP: nonneg combination of {-G1, K1} * monomials with all coefficients <= 0."""
import sys, time, json
import c_polys, c_lp
net, X, deg = sys.argv[1], sys.argv[2], int(sys.argv[3])
P = c_polys.polys(net, X); ctx = P['S']['ctx']; nv = ctx.nvars()
gens = [-P['G1'], P['K1']]
allowed = [k for k in range(nv) if k != P['i']]
for d in range(0, deg + 1):
    t = time.time()
    M = c_lp.monos(nv, d, allowed)
    res, labels, nrow, ncol = c_lp.search(gens, [M, M], nv, time_limit=900)
    print(net, X, 'deg', d, 'rows', nrow, 'cols', ncol, res.status, res.message[:50], round(time.time() - t, 1), flush=True)
    if res.status == 0:
        used = [(['-G1', 'K1'][labels[k][0]], labels[k][1], float(v)) for k, v in enumerate(res.x) if v > 1e-12]
        print('  support', len(used))
        json.dump(dict(net=net, X=X, deg=d, used=used), open(f'lp_never_{net}_{X}.json', 'w'))
        break
