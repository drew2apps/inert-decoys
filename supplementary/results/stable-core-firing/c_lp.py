"""LP search for Positivstellensatz-type certificates with nonnegative-coefficient multipliers.
Given generators g_j (each > 0 on the bad set), find lambda >= 0, not all zero, with
 sum_j sum_{mon in M_j} lambda_{j,mon} * mon * g_j having ALL coefficients <= 0.
Evaluated on the bad set the left side would be > 0, contradiction. Exact re-verification is separate."""
import itertools, numpy as np, scipy.sparse as sps
from scipy.optimize import linprog

def monos(nv, deg, allowed):
    out = [tuple([0] * nv)]
    for dg in range(1, deg + 1):
        for comb in itertools.combinations_with_replacement(allowed, dg):
            e = [0] * nv
            for c in comb: e[c] += 1
            out.append(tuple(e))
    return out

def search(gens, mults, nv, time_limit=600):
    """gens: list of fmpz_mpoly; mults: list of lists of exponent tuples (one list per gen)."""
    cols = []; idx = {}; rows = []; vals = []; cj = 0; labels = []
    for j, (g, M) in enumerate(zip(gens, mults)):
        gm = [(tuple(e), int(c)) for e, c in zip(g.monoms(), g.coeffs())]
        for mon in M:
            for e, c in gm:
                key = tuple(a + b for a, b in zip(e, mon))
                r = idx.setdefault(key, len(idx))
                rows.append(r); vals.append(float(c))
                cols.append(cj)
            labels.append((j, mon)); cj += 1
    A = sps.csr_matrix((vals, (rows, cols)), shape=(len(idx), cj))
    # scale rows
    rs = np.asarray(abs(A).max(1).todense()).ravel(); rs[rs == 0] = 1
    A = sps.diags(1 / rs) @ A
    res = linprog(c=np.zeros(cj), A_ub=A, b_ub=np.zeros(len(idx)), A_eq=np.ones((1, cj)), b_eq=[1.0],
                  bounds=(0, None), method='highs', options=dict(time_limit=time_limit))
    return res, labels, len(idx), cj
