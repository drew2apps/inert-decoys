"""First Lyapunov coefficient along the low-frequency Hopf curve emanating from a decoy double-zero point (study `sign-lemmas-and-witnesses`).
l1 = (1/(2w)) Re[ <p, C(q,q,qb)> - 2<p, B(q, A^-1 B(q,qb))> + <p, B(qb, (2iw - A)^-1 B(q,q))> ] (Kuznetsov), C = 0 (quadratic).
Reduced coordinates as in bt.py. 50-digit mpmath for the linear algebra; exact rationals for the steady state."""
import json, sys, os
import sympy as sp, mpmath as mp
from fractions import Fraction as Fr
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'decoy-criterion'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import qlib
from bt import build, Bfull
mp.mp.dps = 50

def ext_point(core_sp, core_rx, core_k, core_x, X, alpha, beta):
    i = core_sp.index(X)
    kon = beta / (2 * core_x[i]); koff = beta / 2; z = alpha / kon; xz = kon * core_x[i] * z / koff
    sp2 = core_sp + ['Z', X + 'Z']; rx2 = [list(r) for r in core_rx] + [[X + '+Z', X + 'Z'], [X + 'Z', X + '+Z']]
    return sp2, rx2, [str(e) for e in core_k] + [str(kon), str(koff)], [str(e) for e in core_x] + [str(z), str(xz)]

def l1_at(species, reactions, k, x):
    d = build(species, reactions, k, x)
    P, Pp, J, H = d['P'], d['Pp'], d['J'], d['H']
    A = mp.matrix((Pp * J * P).tolist())
    m = A.rows
    E, ER = mp.eig(A)
    E2, EL = mp.eig(A.T)
    j = max(range(m), key=lambda t: (mp.im(E[t]) > 0, -abs(mp.re(E[t]))))
    lam = E[j]; w = mp.im(lam)
    q = ER[:, j]
    jl = min(range(m), key=lambda t: abs(E2[t] - mp.conj(lam)))
    p = EL[:, jl]
    # normalise <p, q> = 1 with <p,q> = sum conj(p) q
    s = sum(mp.conj(p[t]) * q[t] for t in range(m)); p = p * (1 / mp.conj(s))
    Pm = mp.matrix(P.tolist()); Ppm = mp.matrix(Pp.tolist())
    Hm = [mp.matrix(Hi.tolist()) for Hi in H]
    def Br(u, v):
        U, V = Pm * u, Pm * v
        out = mp.matrix([[(U.T * Hi * V)[0, 0]] for Hi in Hm])
        return Ppm * out
    qb = mp.matrix([[mp.conj(q[t])] for t in range(m)])
    inner = lambda a, b: sum(mp.conj(a[t]) * b[t] for t in range(m))
    t1 = Br(q, mp.lu_solve(A, Br(q, qb)))
    t2 = Br(qb, mp.lu_solve(2j * w * mp.eye(m) - A, Br(q, q)))
    l1 = mp.re(-2 * inner(p, t1) + inner(p, t2)) / (2 * w)
    others = sorted([E[t] for t in range(m) if t != j and abs(E[t] - mp.conj(lam)) > 1e-30], key=lambda z: mp.re(z))
    return lam, l1, others

if __name__ == '__main__':
    e = json.load(open(sys.argv[1]))
    nc = len(e['species']) - 2
    sp0, rx0 = e['species'][:nc], [tuple(r) for r in e['reactions'][:-2]]
    k0, x0 = [Fr(v) for v in e['k'][:-2]], [Fr(v) for v in e['x'][:nc]]
    X = e['species'][-1][:-1]
    N, Y = qlib.matrices(sp0, rx0)
    v = [k0[r] * __import__('math').prod([x0[s] ** Y[s][r] for s in range(nc)]) for r in range(len(rx0))]
    J = qlib.jac(N, Y, v, x0)
    p, r = qlib.charpoly(J), qlib.charpoly(qlib.minor(J, sp0.index(X)))
    for w in [Fr(1, 2000), Fr(1, 500), Fr(1, 100), Fr(1, 30)]:
        re, im = qlib.phi(p, r, w)
        if not (re < 0 and im > 0): print('w', w, 'not in quadrant'); continue
        beta = w * (-re) / im; alpha = im * (beta * beta + w * w) / w
        s2, r2, k2, x2 = ext_point(sp0, rx0, k0, x0, X, alpha, beta)
        lam, l1, oth = l1_at(s2, r2, k2, x2)
        print('w=%s alpha=%.6g beta=%.6g  lam=%s  l1=%s  max Re(others)=%s' % (w, float(alpha), float(beta), mp.nstr(lam, 8), mp.nstr(l1, 8), mp.nstr(max(mp.re(z) for z in oth), 6)))
