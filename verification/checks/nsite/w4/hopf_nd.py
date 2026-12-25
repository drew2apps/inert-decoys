"""(H1)-(H3) of Proposition BTHopf at double-zero points, exact rational arithmetic (sympy matrices over QQ).
Extended system: core n-site cycle + decoy X + Z <-> XZ (kon, koff), realisation kon = c*beta0/x_X (default c = 1/2).
Work on the stoichiometric subspace V (span of reaction vectors) in a column basis B: A = Jf|_V, Btilde = D^2 f|_V.
(H1) charpoly(A) = lam^2 * Q with Q Hurwitz (exact Routh) ; (H2) rank A = dim V - 1 ;
(H3) Jordan chain A q0 = 0, A q1 = q0, A^T p1 = 0, A^T p0 = p1, <p1,q1> = 1, <p0,q1> = 0:
     a = 1/2 <p1, B(q0,q0)>, b = <p0, B(q0,q0)> + <p1, B(q0,q1)> (Kuznetsov, BT normal form); sign(ab) and a/b are
     invariant under the remaining freedom.
Validation: the paper's Example (n = 2, X = M1E) gives a/b = -38747308/1829692085."""
import sys, os, json
from fractions import Fraction as Fr
import sympy as S
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'checks'))
from nsite_closed_form import species
from nsite_tools import reactions, nR_exact

def build(n, x, k, X, alpha, beta, c=Fr(1, 2)):
    sp = species(n) + ['XZ', 'Z']; ix = {s: i for i, s in enumerate(sp)}; m = len(sp)
    rx = [(a, b, kk) for (a, b, _), kk in zip(reactions(n), k)]
    kon = c*beta/x[X]; koff = beta - kon*x[X]; z = alpha/kon; xz = kon*x[X]*z/koff
    xs = dict(x); xs['Z'] = z; xs['XZ'] = xz
    rx += [({X: 1, 'Z': 1}, {'XZ': 1}, kon), ({'XZ': 1}, {X: 1, 'Z': 1}, koff)]
    N = S.zeros(m, len(rx)); f = S.zeros(m, 1)
    for j, (a, b, kk) in enumerate(rx):
        for s_, cc in a.items(): N[ix[s_], j] -= cc
        for s_, cc in b.items(): N[ix[s_], j] += cc
    xv = [S.Rational(xs[s_].numerator, xs[s_].denominator) for s_ in sp]
    # steady state check
    flux = []
    for a, b, kk in rx:
        v = S.Rational(Fr(kk).numerator, Fr(kk).denominator)
        for s_, cc in a.items(): v *= xv[ix[s_]]**cc
        flux.append(v)
    assert N*S.Matrix(flux) == S.zeros(m, 1), 'not a steady state'
    J = S.zeros(m, m); Hs = []   # Hs: list of (i, a, b, coeff) for second derivatives of bimolecular terms
    for j, (a, b, kk) in enumerate(rx):
        kq = S.Rational(Fr(kk).numerator, Fr(kk).denominator)
        srcs = list(a.items())
        for t, yt in srcs:
            d = kq*yt
            for s_, cc in srcs:
                if s_ != t: d *= xv[ix[s_]]**cc
            for i in range(m):
                if N[i, j]: J[i, ix[t]] += N[i, j]*d
        if len(srcs) == 2:
            (s1, _), (s2, _) = srcs
            for i in range(m):
                if N[i, j]: Hs.append((i, ix[s1], ix[s2], N[i, j]*kq))
    return sp, N, J, Hs

def analyse(n, x, k, X, alpha, beta, c=Fr(1, 2)):
    sp, N, J, Hs = build(n, x, k, X, alpha, beta, c)
    m = len(sp)
    piv = N.rref()[1]; B = N[:, list(piv)]; d = B.shape[1]
    G = (B.T*B).inv()*B.T
    A = G*J*B
    lam = S.Symbol('lam')
    cp = A.charpoly(lam).all_coeffs()[::-1]       # low -> high
    H1 = cp[0] == 0 and cp[1] == 0 and cp[2] != 0
    rest = [Fr(int(S.fraction(v)[0]), int(S.fraction(v)[1])) for v in cp[2:]]
    H1 = H1 and nR_exact(rest) == 0 and all(v > 0 for v in rest)   # Routh: all other roots in open left half-plane
    rank = A.rank(); H2 = rank == d - 1
    def Bf(u, v):          # D^2 f (B u, B v), full coordinates
        U = B*u; Vv = B*v; out = S.zeros(m, 1)
        for i, a1, a2, cc in Hs:
            out[i] += cc*(U[a1]*Vv[a2] + U[a2]*Vv[a1])
        return G*out
    q0 = A.nullspace()[0]
    q1 = (A.row_join(q0)).gauss_jordan_solve(q0)[0] if False else None
    sol, params = A.gauss_jordan_solve(q0); q1 = sol.subs({p: 0 for p in params})
    p1 = A.T.nullspace()[0]
    sol, params = A.T.gauss_jordan_solve(p1); p0 = sol.subs({p: 0 for p in params})
    sc = (p1.T*q1)[0]; p1 = p1/sc; p0 = p0/sc
    t = (p0.T*q1)[0]; p0 = p0 - t*p1
    assert (p1.T*q1)[0] == 1 and (p0.T*q1)[0] == 0 and (p0.T*q0)[0] == 1 and (p1.T*q0)[0] == 0
    B00 = Bf(q0, q0); B01 = Bf(q0, q1)
    a = (p1.T*B00)[0]/2; b = (p0.T*B00)[0] + (p1.T*B01)[0]
    return dict(dim=d, H1=bool(H1), H2=bool(H2), a_nonzero=a != 0, b_nonzero=b != 0, ab_sign=int(S.sign(a*b)),
                a_over_b=str(a/b) if b != 0 else None)

if __name__ == '__main__':
    # paper Example: (M,Mp,Mpp,E,F,ME,MpE,MppF,MpF) = (1,1/4,1,2,1,4,2,4,1), k = (2,1,1,1/4,1/2,1/8,16,4)
    x = dict(M0=Fr(1), M1=Fr(1, 4), M2=Fr(1), E=Fr(2), F=Fr(1), M0E=Fr(4), M1E=Fr(2), M2F=Fr(4), M1F=Fr(1))
    # our reaction order per site: bind E, cat E, bind F, cat F (site 0: M0/M1, site 1: M1/M2)
    k = [Fr(2), Fr(1), Fr(16), Fr(4), Fr(1), Fr(1, 4), Fr(1, 2), Fr(1, 8)]
    for c in (Fr(1, 2), Fr(1, 10), Fr(9, 10)):
        print('paper example, kon = %s*beta/x_X:' % c, analyse(2, x, k, 'M1E', Fr(2, 37), Fr(1, 37), c), flush=True)
