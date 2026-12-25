"""Shared tools: unit-flux matrix K(phi), Jacobian J = K diag(h), reduced polynomials p (core) and r (X clamped),
exact via python-flint. Species order as nsite_closed_form.species(n)."""
from fractions import Fraction as Fr
from flint import fmpq_mat, fmpq, fmpq_poly
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from nsite_closed_form import species, cT

def reactions(n):
    rx = []
    for k in range(n):
        rx += [({f'M{k}': 1, 'E': 1}, {f'M{k}E': 1}, k), ({f'M{k}E': 1}, {f'M{k+1}': 1, 'E': 1}, k),
               ({f'M{k+1}': 1, 'F': 1}, {f'M{k+1}F': 1}, k), ({f'M{k+1}F': 1}, {f'M{k}': 1, 'F': 1}, k)]
    return rx

def jac(n, phi, h):
    sp = species(n); ix = {s: i for i, s in enumerate(sp)}; m = len(sp)
    J = [[Fr(0)]*m for _ in range(m)]
    for a, b, k in reactions(n):
        net = {}
        for s, c in a.items(): net[s] = net.get(s, 0) - c
        for s, c in b.items(): net[s] = net.get(s, 0) + c
        for s, c in net.items():
            for t, y in a.items(): J[ix[s]][ix[t]] += c*y*phi[k]*h[ix[t]]
    return J

def charpoly(J):
    m = len(J)
    P = fmpq_mat(m, m, [fmpq(x.numerator, x.denominator) for r in J for x in r]).charpoly()
    return [Fr(int(P[i].p), int(P[i].q)) for i in range(m+1)]   # coeff of lam^i

def reduced(n, phi, h, clamp=None, c=3):
    J = jac(n, phi, h)
    if clamp is not None:
        for row in J: row[clamp] = Fr(0)
    co = charpoly(J)
    assert all(x == 0 for x in co[:c]), co[:c]
    return co[c:]                               # p_0, p_1, ..., p_s (=1)

def P_closed(n, x):
    """closed form P(x) = sum_T c_T x^T, x a dict species -> value."""
    tot = Fr(0)
    for T, v in cT(n).items():
        a, b, c = tuple(T); tot += v*x[a]*x[b]*x[c]
    return tot

def nR_exact(coefs):
    """number of roots with positive real part, exact via Routh array over Q (coefs: low->high, monic);
    returns None if the Routh array is singular (root on the axis or degenerate)."""
    a = list(reversed(coefs))   # high -> low
    deg = len(a) - 1
    r0 = a[0::2]; r1 = a[1::2]
    rows = [r0, r1 + [Fr(0)]*(len(r0)-len(r1))]
    for i in range(deg-1):
        p, q = rows[-2], rows[-1]
        if q[0] == 0: return None
        new = [(q[0]*p[j+1] - p[0]*q[j+1])/q[0] for j in range(len(p)-1)] + [Fr(0)]
        rows.append(new)
    first = [r[0] for r in rows[:deg+1]]
    if any(f == 0 for f in first): return None
    return sum(1 for i in range(len(first)-1) if (first[i] > 0) != (first[i+1] > 0))
