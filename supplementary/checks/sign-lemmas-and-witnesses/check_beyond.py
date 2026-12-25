"""check `sign-lemmas-and-witnesses` H5: independent check of study `sign-lemmas-and-witnesses`'s Theorem-D firing and exact decoy Hopf witnesses on SBML-derived networks.
Own parser for data/extraction.json (alpha = reactant exponents, nu = net stoichiometry), own Jacobian, flint char
polys, own Routh-Hurwitz, own transversality (Re dlambda/dalpha at i w, from Q1: dF/dalpha = lambda r_X).
The binder is realised with kon = beta/(3 x_X) (study `sign-lemmas-and-witnesses` uses beta/(2 x_X)); (alpha, beta) are what matter."""
import json, math, sys, os
from fractions import Fraction as Fr
import flint
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_bt import rref, nullspace, T, C, peval, charpoly, strip0
DATA = '../../data/'
def load(mid):
    e = json.load(open(DATA + 'extraction.json'))[mid]; S = e['species']; n = len(S)
    N = [[0] * len(e['reactions']) for _ in S]; Y = [[0] * len(e['reactions']) for _ in S]; k = []
    for j, r in enumerate(e['reactions']):
        for i, a in r['alpha'].items(): Y[int(i)][j] = int(a)
        for i, a in r['nu'].items():
            f = Fr(a); assert f.denominator == 1; N[int(i)][j] = int(f)
        k.append(Fr(r['k']) if r.get('k') not in (None, '') else None)
    return S, N, Y, k
def fluxes(N, Y, k, x):
    return [k[j] * math.prod([x[s] ** Y[s][j] for s in range(len(x))]) for j in range(len(k))]
def jac(N, Y, v, x):
    n = len(x); return [[sum(N[i][r] * v[r] * Y[j][r] / x[j] for r in range(len(v))) for j in range(n)] for i in range(n)]
def minor(J, i): return [[J[a][b] for b in range(len(J)) if b != i] for a in range(len(J)) if a != i]
def nz(p): return next(i for i, a in enumerate(p) if a != 0)
def routh_stable(g):  # g low->high, all roots Re<0 ? (exact Routh array; None if a zero pivot appears)
    a = list(reversed(g))
    if a[0] < 0: a = [-e for e in a]
    if any(e <= 0 for e in a): return False
    r0, r1 = a[0::2], a[1::2]
    while r1:
        if r1[0] == 0: return None
        nr = [r0[i + 1] - r0[0] * (r1[i + 1] if i + 1 < len(r1) else 0) / r1[0] for i in range(len(r0) - 1)]
        if nr and nr[0] <= 0: return False
        r0, r1 = r1, nr
    return True
def pdiv(p, d):  # low->high
    p = list(p); q = [Fr(0)] * (len(p) - len(d) + 1)
    for i in range(len(q) - 1, -1, -1):
        q[i] = p[i + len(d) - 1] / d[-1]
        for j in range(len(d)): p[i + j] -= q[i] * d[j]
    return q, p[:len(d) - 1]
def pderiv(p): return [i * a for i, a in enumerate(p)][1:]
def decide_X(J, i):
    p = charpoly(J); r = charpoly(minor(J, i)); cz, rz = nz(p), nz(r)
    return p, r, cz, rz
def witness(S, N, Y, k, x, X, ws=None):
    """exact decoy Hopf witness: returns dict"""
    v = fluxes(N, Y, k, x); assert all(sum(N[a][b] * v[b] for b in range(len(v))) == 0 for a in range(len(S)))
    J = jac(N, Y, v, x); i = S.index(X); p, r, cz, rz = decide_X(J, i)
    pr, rr = p[cz:], r[rz:]
    out = dict(X=X, c=cz, X_in_law=(rz == cz - 1), p0=pr[0], r0=rr[0], W=pr[1] * rr[0] - pr[0] * rr[1])
    if not (rz == cz - 1 and pr[0] * rr[0] < 0 and out['W'] > 0): out['fires'] = False; return out
    out['fires'] = True
    for w in ws or [Fr(1, 10 ** e) for e in range(2, 9)]:
        ph = peval(pr, C(0, w)) / peval(rr, C(0, w))
        if ph.r < 0 and ph.i > 0: break
    else:
        out['omega'] = None; return out
    beta = w * (-ph.r) / ph.i; alpha = ph.i * (beta * beta + w * w) / w
    kon = beta / (3 * x[i]); koff = beta - kon * x[i]; z = alpha / kon; xz = kon * x[i] * z / koff
    n = len(S); S2 = S + ['_Z', '_XZ']
    N2 = [row + [0, 0] for row in N] + [[0] * len(k) + [-1, 1], [0] * len(k) + [1, -1]]
    N2[i][-2] = -1; N2[i][-1] = 1
    Y2 = [row + [0, 0] for row in Y] + [[0] * len(k) + [1, 0], [0] * len(k) + [0, 1]]; Y2[i][-2] = 1
    k2 = list(k) + [kon, koff]; x2 = list(x) + [z, xz]
    v2 = fluxes(N2, Y2, k2, x2); assert all(sum(N2[a][b] * v2[b] for b in range(len(v2))) == 0 for a in range(n + 2))
    chi = charpoly(jac(N2, Y2, v2, x2)); c2 = nz(chi)
    q1 = chi == [Fr(0)] + [a + b for a, b in zip(
        [beta * e for e in p] + [Fr(0)], [Fr(0)] + p)] if False else None
    # Q1: chi = l[(l+beta)p + alpha l r]
    lp = [Fr(0)] + p; bp = [beta * e for e in p] + [Fr(0)]; alr = [Fr(0)] + [alpha * e for e in r] + [Fr(0)]
    rhs = [Fr(0)] + [a + b + c for a, b, c in zip(lp, bp, alr)]
    q1 = chi == rhs
    g, rem = pdiv(chi[c2:], [w * w, Fr(0), Fr(1)])
    stab = routh_stable(g)
    F = chi[1:]; lam = C(0, w)
    tr = (lam * peval(r, lam) / peval(pderiv(F), lam))     # -dlambda/dalpha
    out.update(omega=w, alpha=alpha, beta=beta, ext_zero_mult=c2, Q1_exact=q1, divisible=all(e == 0 for e in rem),
               rest_stable=stab, G0_nonzero=(g[0] != 0), Re_dlam_dalpha_sign=(-1 if tr.r > 0 else 1 if tr.r < 0 else 0))
    out['ok'] = bool(q1 and out['divisible'] and stab and c2 == cz + 1 and tr.r != 0)
    return out
def laws(N): return len(nullspace(T(N))) if N and N[0] else len(N)
