"""ME/MppF never: certificate a(u)*G1 - b(u)*K1 >= 0 coefficientwise with a, b polynomials in (u, c) only."""
import sys, time, json
import c_polys, c_lp
net, X, deg = sys.argv[1], sys.argv[2], int(sys.argv[3])
P = c_polys.polys(net, X); ctx = P['S']['ctx']; nv = ctx.nvars()
allowed = [nv - 1] + [k for k, nm in enumerate(P['S']['cn'], start=len(P['S']['hn']))]
gens = [-P['G1'], P['K1']]
for d in range(0, deg + 1):
    t = time.time(); M = c_lp.monos(nv, d, allowed)
    res, labels, nrow, ncol = c_lp.search(gens, [M, M], nv, time_limit=600)
    print(net, X, 'deg', d, 'rows', nrow, 'cols', ncol, res.status, round(time.time() - t, 1), flush=True)
    if res.status == 0: print('FOUND'); break
