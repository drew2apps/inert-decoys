"""Rigorous (ball arithmetic, python-flint arb/acb) enclosure of the first Lyapunov coefficient at the Hopf point
t* of a fixed-flux family h_j = t, for the n-site cycle reduced by its three conservation laws (E, F, M0 eliminated).

Kuznetsov (Elements of Applied Bifurcation Theory, 3rd ed., eq. (3.20)), with C = 0 because every rate is at most
quadratic in the concentrations and the reduction is affine:
  l1 = 1/(2w) Re[ -2 <p, B(q, A^{-1} B(q, qbar))> + <p, B(qbar, (2iw - A)^{-1} B(q, q))> ],
  A q = i w q, A^T p = -i w p, <p, q> = conj(p)^T q = 1.
Enclosures: t* by exact rational bisection; eigenvalue by acb_poly.roots of det(lambda - A); eigenvectors by solving
the square system obtained by fixing one component and dropping one equation (valid at the true eigenvalue because
that submatrix is nonsingular there, which a finite ball solution certifies).
"""
import sys, os
from fractions import Fraction as Fr
from flint import arb, acb, arb_mat, acb_mat, acb_poly, ctx
sys.path.insert(0, os.path.dirname(__file__))
import nlib as L

ctx.prec = 1200

def fr2arb(q): return arb(q.numerator) / q.denominator

def reduce_setup(net):
    n = net['n']; sp = net['sp']; idx = net['idx']
    elim = ['E', 'F', 'M0']
    keep = [s for s in sp if s not in elim]
    # P: full direction from reduced direction (d x_full = P d y)
    P = [[0] * len(keep) for _ in sp]
    for c, s in enumerate(keep):
        P[idx[s]][c] = 1
        if s.endswith('E') and s != 'E': P[idx['E']][c] -= 1
        if s.endswith('F') and s != 'F': P[idx['F']][c] -= 1
        P[idx['M0']][c] -= 1  # every non-M0 substrate form counts in S_tot
        if s in ('E', 'F'): pass
    # E and F are not substrate forms: fix the M0 column for them (they are eliminated anyway, never in keep)
    return keep, P

def build_ball(net, x, v, j, tball):
    """x: exact Fractions except x_j = 1/t (t ball). Returns A (acb_mat s x s), Bfun."""
    sp = net['sp']; idx = net['idx']; m = len(sp)
    X = [fr2arb(Fr(xi)) for xi in x]; X[j] = 1 / tball
    K = []
    for r, (a, b, *_ ) in enumerate(net['rx']):
        mono = arb(1)
        for s, c in a.items(): mono *= X[idx[s]] ** c
        K.append(fr2arb(Fr(v[r])) / mono)
    Y, N = L.matrices(net)
    keep, P = reduce_setup(net)
    kidx = [idx[s] for s in keep]; s_ = len(keep)
    # full Jacobian
    Jf = [[arb(0)] * m for _ in range(m)]
    for r, (a, b, *_ ) in enumerate(net['rx']):
        for s, c in a.items():
            d = K[r] * c * X[idx[s]] ** (c - 1)
            for s2, c2 in a.items():
                if s2 != s: d *= X[idx[s2]] ** c2
            col = idx[s]
            for row in range(m):
                if N[row][r]: Jf[row][col] += N[row][r] * d
    A = [[sum((Jf[kidx[i]][l] * P[l][c] for l in range(m) if P[l][c]), arb(0)) for c in range(s_)] for i in range(s_)]
    def B(u, w):  # u, w reduced acb vectors -> reduced acb vector
        U = [sum((u[c] * P[l][c] for c in range(s_) if P[l][c]), acb(0)) for l in range(m)]
        W = [sum((w[c] * P[l][c] for c in range(s_) if P[l][c]), acb(0)) for l in range(m)]
        out = [acb(0)] * m
        for r, (a, b, *_ ) in enumerate(net['rx']):
            if sum(a.values()) < 2: continue
            items = list(a.items())
            if len(items) == 2:
                (s1, _), (s2, _) = items
                d2 = K[r] * (U[idx[s1]] * W[idx[s2]] + U[idx[s2]] * W[idx[s1]])
            else:
                (s1, c1), = items; d2 = K[r] * 2 * U[idx[s1]] * W[idx[s1]]
            for row in range(m):
                if N[row][r]: out[row] += N[row][r] * d2
        return [out[kidx[i]] for i in range(s_)]
    return A, B, s_

def solve_fixed(Mrows, s_, fix=0, drop=0):
    """solve M z = 0 with z[fix] = 1, dropping equation `drop`; M acb rows."""
    rows = [r for r in range(s_) if r != drop]; cols = [c for c in range(s_) if c != fix]
    S = acb_mat([[Mrows[r][c] for c in cols] for r in rows])
    rhs = acb_mat([[-Mrows[r][fix]] for r in rows])
    sol = S.solve(rhs)
    z = [acb(1)] * s_
    for k, c in enumerate(cols): z[c] = sol[k, 0]
    return z

def l1_ball(net, x, v, j, tball, w_hint):
    A, B, s_ = build_ball(net, x, v, j, tball)
    Am = arb_mat(A)
    cp = Am.charpoly()
    roots = acb_poly([acb(c) for c in cp.coeffs()]).roots(tol=arb(10)**-50, maxprec=4000)
    lam = min((r for r in roots if r.imag > 0), key=lambda r: abs(r.imag - w_hint))
    w = lam.imag
    Aa = [[acb(e) for e in row] for row in A]
    M = [[Aa[r][c] - (lam if r == c else 0) for c in range(s_)] for r in range(s_)]
    q = solve_fixed(M, s_)
    MT = [[Aa[c][r] + (lam if r == c else 0) for c in range(s_)] for r in range(s_)]  # A^T + i w  (lam = i w approx)
    p0 = solve_fixed(MT, s_)
    # normalise <p,q> = conj(p)^T q = 1
    ip = sum((p0[i].conjugate() * q[i] for i in range(s_)), acb(0))
    p = [pi / ip.conjugate() for pi in p0]
    qb = [qi.conjugate() for qi in q]
    Am_acb = acb_mat(Aa)
    b1 = B(q, qb)
    u1 = Am_acb.solve(acb_mat([[e] for e in b1]))
    u1 = [u1[i, 0] for i in range(s_)]
    b2 = B(q, q)
    M2 = acb_mat([[(2 * lam if r == c else 0) - Aa[r][c] for c in range(s_)] for r in range(s_)])
    u2 = M2.solve(acb_mat([[e] for e in b2])); u2 = [u2[i, 0] for i in range(s_)]
    t1 = B(q, u1); t2 = B(qb, u2)
    val = sum((p[i].conjugate() * (-2 * t1[i] + t2[i]) for i in range(s_)), acb(0))
    l1 = val.real / (2 * w)
    return l1, lam, roots
