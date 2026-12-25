"""siphon test copied from prototype/crnlib.py (Angeli-De Leenheer-Sontag criterion)."""
from itertools import combinations
import numpy as np
from scipy.optimize import linprog
def siphons(Y, P):
    """minimal siphons by brute force for small n: Z is a siphon if every reaction producing a species
    of Z consumes a species of Z. Y = reactant matrix, P = product matrix (n x r)."""
    n, r = Y.shape
    out = []
    for size in range(1, n + 1):
        for Z in combinations(range(n), size):
            if any(set(m) <= set(Z) for m in out):
                continue
            ok = True
            for j in range(r):
                if any(P[i, j] > 0 for i in Z) and not any(Y[i, j] > 0 for i in Z):
                    ok = False; break
            if ok:
                out.append(Z)
        if n > 14 and size > 6:
            return None
    return out


def critical_siphons_ok(Y, P, N):
    """every minimal siphon contains the support of a nonnegative conservation law -> no boundary
    steady states in classes with positive totals (Angeli, De Leenheer, Sontag 2007)."""
    S = siphons(Y, P)
    if S is None:
        return None
    n = N.shape[0]
    for Z in S:
        # nonneg w with w^T N = 0, support within Z, nonzero
        bounds = [(0, None) if i in Z else (0, 0) for i in range(n)]
        res = linprog(-np.ones(n), A_eq=N.T, b_eq=np.zeros(N.shape[1]), A_ub=np.ones((1, n)), b_ub=[1],
                      bounds=bounds, method='highs')
        if not res.success or res.x.sum() < 1e-9:
            return False
    return True


