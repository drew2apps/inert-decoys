"""Bihomogeneous LP: prove T > 0 on {a6 = 0} (positive orthant), Lemma-A5 style.
Find sigma >= 0 (coefficientwise, bidegree (kh, kc)) and free mu (bidegree matching) with
 sigma * T - mu * a6 having all coefficients >= 0 and sigma != 0 (normalised).
Then at a positive point with a6 = 0: sigma*T >= 0 strictly? -- we require the result P to be nonzero with all
coefficients >= 0; then sigma*T = P > 0 at positive points, and sigma > 0, so T > 0.
(We maximise delta with coef >= delta * rowscale on the support of sigma*T, delta capped at 1.)
usage: python3 lp_eq.py NET X TARGET kh kc TARGET in {G, a5}"""
import sys, time, pickle, itertools, numpy as np, scipy.sparse as sps
from scipy.optimize import linprog
import plib


def bihom_monos(hidx, cidx, nv, kh, kc):
    out = []
    for ch in itertools.combinations_with_replacement(hidx, kh):
        for cc in itertools.combinations_with_replacement(cidx, kc):
            e = [0] * nv
            for v in ch + cc: e[v] += 1
            out.append(tuple(e))
    return out


def bidegree(f, hidx, cidx):
    E = np.array(f.monoms())
    dh = set(E[:, hidx].sum(1)); dc = set(E[:, cidx].sum(1))
    assert len(dh) == 1 and len(dc) == 1, (dh, dc)
    return dh.pop(), dc.pop()


def run(net, X, target, kh, kc, time_limit=int(__import__("os").environ.get("TL", "1500"))):
    S, a, b, d, m, i = plib.bd(net, X)
    hX = S['H'][i]
    if target == 'G':
        T = a[m - 1] ** 2 + hX * (a[m - 2] * d[m] - a[m - 1] * d[m - 1])
    elif target == 'a5':
        T = a[m - 1]
    elif target == 'b5':                      # clamped fold lemma: b6 = 0 => b5 > 0
        T = b[m - 1]
    elif target == 'd5':                      # limit fold lemma: d6 = 0 => d5 > 0
        T = d[m - 1]
    elif target == 'Lam':                     # edge lemma: d6 = 0 => Lam = b5 d5 - b6 d4 > 0
        T = b[m - 1] * d[m - 1] - b[m] * d[m - 2]
    else:
        raise SystemExit('target?')
    a6 = b[m] if target == 'b5' else (d[m] if target in ('d5', 'Lam') else a[m]); nv = S['ctx'].nvars()
    hidx = list(range(len(S['hn']))); cidx = [len(S['hn']) + j for j in range(len(S['cn']))]
    dT = bidegree(T, hidx, cidx); d6 = bidegree(a6, hidx, cidx)
    Ms = bihom_monos(hidx, cidx, nv, kh, kc)
    Mm = bihom_monos(hidx, cidx, nv, kh + dT[0] - d6[0], kc + dT[1] - d6[1])
    ET = np.array(T.monoms(), dtype=np.int64); CT = np.array([int(c) for c in T.coeffs()], float)
    Ea = np.array(a6.monoms(), dtype=np.int64); Ca = np.array([int(c) for c in a6.coeffs()], float)
    idx = {}; rows = []; cols = []; vals = []
    def key(e): return e.tobytes()
    cj = 0
    for mon in Ms:
        E = ET + np.array(mon, dtype=np.int64)
        for r_, c in zip(E, CT):
            k = key(r_); r = idx.setdefault(k, len(idx)); rows.append(r); cols.append(cj); vals.append(c)
        cj += 1
    ns = cj
    for mon in Mm:
        E = Ea + np.array(mon, dtype=np.int64)
        for r_, c in zip(E, Ca):
            k = key(r_); r = idx.setdefault(k, len(idx)); rows.append(r); cols.append(cj); vals.append(-c)
        cj += 1
    A = sps.csr_matrix((vals, (rows, cols)), shape=(len(idx), cj))
    nrow, ncol = A.shape
    rs = np.asarray(abs(A).max(1).todense()).ravel(); rs[rs == 0] = 1
    As = sps.diags(1 / rs) @ A
    # constraints: -As x + delta * ind_supp <= 0 -> coefficients >= delta on rows (all rows; rows outside the
    # support of sigma*T may be forced to be >= delta too, which is stronger; use delta only on rows hit by sigma*T)
    hitS = np.asarray((abs(A[:, :ns]).sum(1) > 0)).ravel().astype(float)
    Aub = sps.hstack([-As, sps.csr_matrix(hitS.reshape(-1, 1))]).tocsr()
    bounds = [(0, None)] * ns + [(None, None)] * (ncol - ns) + [(None, 1.0)]
    Aeq = np.zeros((1, ncol + 1)); Aeq[0, :ns] = 1
    c = np.zeros(ncol + 1); c[-1] = -1
    t = time.time()
    res = linprog(c, A_ub=Aub, b_ub=np.zeros(nrow), A_eq=Aeq, b_eq=[1.0], bounds=bounds, method=__import__('os').environ.get('METHOD', 'highs'),
                  options=dict(time_limit=time_limit))
    print(net, X, target, 'kh', kh, 'kc', kc, 'rows', nrow, 'cols', ncol, 'status', res.status,
          'delta', None if res.x is None else res.x[-1], round(time.time() - t, 1), 's', flush=True)
    return res, dict(Ms=Ms, Mm=Mm, ns=ns, T=T, a6=a6, S=S)


if __name__ == '__main__':
    net, X, target, kh, kc = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
    res, info = run(net, X, target, kh, kc)
    if res.status == 0 and res.x[-1] > -1e-9:
        pickle.dump(dict(x=res.x, Ms=info['Ms'], Mm=info['Mm'], ns=info['ns'], net=net, X=X, target=target, kh=kh, kc=kc),
                    open(f'lpeq_{net}_{X}_{target}_{kh}_{kc}.pkl', 'wb'))
