"""Boundary-crossing certificates for 'zeta = D/R never in the open second quadrant' (X = ME, MppF; any state).
If zeta(iw) were in open Q2 for some w > 0, then (low-frequency exclusion, proved) the curve w -> zeta(iw) meets the
boundary of Q2 at some w* > 0. So it suffices to prove, for u = w^2 > 0 and all positive parameters:
 (I) G1 = 0 => K1 < 0 certificate sigma*(-K1) - mu*G1 = P >= 0 coefficientwise, P != 0
 (II) K1 = 0 => G1 > 0 certificate sigma*G1 - mu*K1 = P >= 0 coefficientwise, P != 0
(sigma >= 0 nonzero, mu free). The variables include u; polynomials are bihomogeneous in (h, c) with u of weight
(2, 2), so multipliers are taken weighted-bihomogeneous.
usage: python3 lp_axis.py NET X I|II kh kc (kh, kc = (h, c)-weights of sigma, u counted with weight 2)"""
import sys, time, pickle, itertools, numpy as np, scipy.sparse as sps
from scipy.optimize import linprog
import plib


def wmonos(hidx, cidx, ui, nv, wh, wc):
    out = []
    for ku in range(0, min(wh, wc) // 2 + 1):
        for ch in itertools.combinations_with_replacement(hidx, wh - 2 * ku):
            for cc in itertools.combinations_with_replacement(cidx, wc - 2 * ku):
                e = [0] * nv
                for v in ch + cc: e[v] += 1
                e[ui] = ku; out.append(tuple(e))
    return out


def wdeg(f, hidx, cidx, ui):
    E = np.array(f.monoms())
    dh = set(E[:, hidx].sum(1) + 2 * E[:, ui]); dc = set(E[:, cidx].sum(1) + 2 * E[:, ui])
    assert len(dh) == 1 and len(dc) == 1, (dh, dc)
    return dh.pop(), dc.pop()


def run(net, X, which, kh, kc, tl=1500):
    P = plib.polys(net, X); S = P['S']; nv = S['ctx'].nvars()
    hidx = list(range(len(S['hn']))); cidx = [len(S['hn']) + j for j in range(len(S['cn']))]; ui = nv - 1
    T, C = (-P['K1'], P['G1']) if which == 'I' else (P['G1'], P['K1'])
    dT = wdeg(T, hidx, cidx, ui); dC = wdeg(C, hidx, cidx, ui)
    Ms = wmonos(hidx, cidx, ui, nv, kh, kc)
    Mm = wmonos(hidx, cidx, ui, nv, kh + dT[0] - dC[0], kc + dT[1] - dC[1])
    ET = np.array(T.monoms(), dtype=np.int64); CT = np.array([int(c) for c in T.coeffs()], float)
    EC = np.array(C.monoms(), dtype=np.int64); CC = np.array([int(c) for c in C.coeffs()], float)
    idx = {}; rows = []; cols = []; vals = []; cj = 0
    for mon in Ms:
        for r_, c in zip(ET + np.array(mon, dtype=np.int64), CT):
            r = idx.setdefault(r_.tobytes(), len(idx)); rows.append(r); cols.append(cj); vals.append(c)
        cj += 1
    ns = cj
    for mon in Mm:
        for r_, c in zip(EC + np.array(mon, dtype=np.int64), CC):
            r = idx.setdefault(r_.tobytes(), len(idx)); rows.append(r); cols.append(cj); vals.append(-c)
        cj += 1
    A = sps.csr_matrix((vals, (rows, cols)), shape=(len(idx), cj)); nrow, ncol = A.shape
    rs = np.asarray(abs(A).max(1).todense()).ravel(); rs[rs == 0] = 1
    As = sps.diags(1 / rs) @ A
    hitS = np.asarray((abs(A[:, :ns]).sum(1) > 0)).ravel().astype(float)
    Aub = sps.hstack([-As, sps.csr_matrix(hitS.reshape(-1, 1))]).tocsr()
    bounds = [(0, None)] * ns + [(None, None)] * (ncol - ns) + [(None, 1.0)]
    Aeq = np.zeros((1, ncol + 1)); Aeq[0, :ns] = 1
    c = np.zeros(ncol + 1); c[-1] = -1
    t = time.time()
    res = linprog(c, A_ub=Aub, b_ub=np.zeros(nrow), A_eq=Aeq, b_eq=[1.0], bounds=bounds, method='highs',
                  options=dict(time_limit=tl))
    print(net, X, which, 'kh', kh, 'kc', kc, 'rows', nrow, 'cols', ncol, 'status', res.status,
          'delta', None if res.x is None else res.x[-1], round(time.time() - t, 1), 's', flush=True)
    if res.status == 0 and res.x[-1] > -1e-9:
        pickle.dump(dict(x=res.x, Ms=Ms, Mm=Mm, ns=ns, net=net, X=X, which=which, kh=kh, kc=kc),
                    open(f'lpaxis_{net}_{X}_{which}_{kh}_{kc}.pkl', 'wb'))
    return res


if __name__ == '__main__':
    import os
    run(sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), int(os.environ.get('TL', '1500')))
