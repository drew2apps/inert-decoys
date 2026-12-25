"""Independent library (shares no code with studies/decoy-unification)."""
from fractions import Fraction as Fr
from flint import fmpq_mat, fmpq, fmpq_poly
import sympy as sp

def species(rx):
    out = []
    for a, b, _ in rx:
        for s in list(a) + list(b):
            if s not in out: out.append(s)
    return out

def stoich(rx, sps):
    N = [[0]*len(rx) for _ in sps]; I = {s: i for i, s in enumerate(sps)}
    for j, (a, b, _) in enumerate(rx):
        for s, c in a.items(): N[I[s]][j] -= c
        for s, c in b.items(): N[I[s]][j] += c
    return N

def is_steady(rx, sps, v):
    N = stoich(rx, sps)
    return all(sum(N[i][j]*Fr(v[rx[j][2]]) for j in range(len(rx))) == 0 for i in range(len(sps)))

def jacobian(rx, sps, x, v):
    """mass action: rate_j = k_j prod x^a ; with k_j = v_j / prod x^a, d rate_j/d x_s = a_s v_j / x_s"""
    I = {s: i for i, s in enumerate(sps)}; n = len(sps)
    J = [[Fr(0)]*n for _ in range(n)]
    for a, b, lab in rx:
        f = Fr(v[lab])
        net = {}
        for s, c in a.items(): net[s] = net.get(s, 0) - c
        for s, c in b.items(): net[s] = net.get(s, 0) + c
        for s, c in a.items():
            d = f*c/Fr(x[s])
            for s2, c2 in net.items():
                J[I[s2]][I[s]] += c2*d
    return J

def rank_cons(rx, sps):
    N = sp.Matrix(stoich(rx, sps)); return len(sps) - N.rank()

def qm(M): return fmpq_mat([[fmpq(e.numerator, e.denominator) for e in r] for r in M])

def cpoly(M):
    """det(lI - M) low->high Fractions"""
    if len(M) == 0: return [Fr(1)]
    c = qm(M).charpoly().coeffs()
    return [Fr(int(z.p), int(z.q)) for z in c]

def submat(M, keep): return [[M[i][j] for j in keep] for i in keep]
