"""LP search for positivity certificates with sign-constrained and free multipliers.
Find sum_j mu_j * g_j with every coefficient <= -delta * scale_row, where
 mu_j = sum_{mon in M_j} x_{j,mon} * mon, x >= 0 for 'pos' generators and free for 'free' ones,
 normalisation sum over x of the 'norm' generators = 1; maximise delta (capped at 1).
'pos' generators must be > 0 (or >= 0) on the bad set; 'free' generators vanish on it (equalities).
If the bad set contained a positive point, the combination would be > 0 there (a 'norm' generator is > 0 and its
multiplier is a nonzero nonnegative polynomial), yet it has all coefficients <= 0: contradiction.
Exact rational re-verification is separate (certify.py)."""
import itertools, numpy as np, scipy.sparse as sps
from scipy.optimize import linprog

RAD = 64


def enc(E):
    E = np.asarray(E, dtype=np.int64)
    out = np.zeros(E.shape[0], dtype=object)
    acc = np.zeros(E.shape[0], dtype=np.int64)
    # fits int64 for nv * 6 bits <= 63 only; use python ints to be safe
    keys = [0] * E.shape[0]
    for r in range(E.shape[0]):
        k = 0
        for e in E[r]:
            k = k * RAD + int(e)
        keys[r] = k
    return keys


def topoly(f):
    return np.array(f.monoms(), dtype=np.int64).reshape(-1, f.context().nvars()), [int(c) for c in f.coeffs()]


def monos(nv, deg, allowed, mindeg=0):
    out = []
    for dg in range(mindeg, deg + 1):
        for comb in itertools.combinations_with_replacement(allowed, dg):
            e = [0] * nv
            for c in comb: e[c] += 1
            out.append(tuple(e))
    return out


def build(gens, mults):
    """gens: list of (E, C) ; mults: list of lists of exponent tuples."""
    idx = {}; rows = []; cols = []; vals = []; labels = []; cj = 0
    for j, ((E, C), M) in enumerate(zip(gens, mults)):
        Cf = np.array(C, float)
        for mon in M:
            keys = enc(E + np.array(mon, dtype=np.int64))
            for kk, c in zip(keys, Cf):
                r = idx.get(kk)
                if r is None:
                    r = len(idx); idx[kk] = r
                rows.append(r); cols.append(cj); vals.append(c)
            labels.append((j, mon)); cj += 1
    A = sps.csr_matrix((vals, (rows, cols)), shape=(len(idx), cj))
    return A, labels, idx


def search(gens, kinds, mults, norm, time_limit=900, delta_cap=1.0):
    A, labels, idx = build(gens, mults)
    nrow, ncol = A.shape
    rs = np.asarray(abs(A).max(1).todense()).ravel(); rs[rs == 0] = 1
    As = sps.diags(1 / rs) @ A
    # variables: x (ncol), delta
    Aub = sps.hstack([As, np.ones((nrow, 1))]).tocsr()        # As x + delta <= 0
    bub = np.zeros(nrow)
    ne = np.array([1.0 if labels[k][0] in norm else 0.0 for k in range(ncol)] + [0.0])
    bounds = [(0, None) if kinds[labels[k][0]] == 'pos' else (None, None) for k in range(ncol)] + [(None, delta_cap)]
    c = np.zeros(ncol + 1); c[-1] = -1
    res = linprog(c, A_ub=Aub, b_ub=bub, A_eq=ne.reshape(1, -1), b_eq=[1.0], bounds=bounds, method='highs',
                  options=dict(time_limit=time_limit, presolve=True))
    return res, labels, A, nrow, ncol
