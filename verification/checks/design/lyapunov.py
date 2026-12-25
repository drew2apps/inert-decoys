"""High-precision (mpmath) Hopf point, omega, dRe/dD and first Lyapunov coefficient, own chart.
usage: python3 -I lyapunov.py KON KD DGUESS [DPS]
l1 by Kuznetsov's formula (C = 0, field quadratic in y), Hermitian pairing <p,q> = conj(p).q = 1.
"""
import sys, os
import numpy as np
import mpmath as mp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen
import design_model as R
import cont


def setup(kon, Kd, Dg, tot=R.TOT):
    m = R.Model(kon, Kd, tot)
    br = cont.run(kon, Kd, Dg * 0.98, 5.0)
    P = [p for p in br[0]['pts'] if 'ev' in p]
    y0, _ = cont.newton_y(m, np.array(P[-1]['y']), Dg, tol=1e-14)
    return y0


def steady(k, y, D, tot):
    y = [mp.mpf(v) for v in y]
    for _ in range(100):
        x = gen.xof(y, D, tot, mp.mpf(0))
        Hv = mp.matrix(gen.H(k, x, mp.mpf(0)))
        A = mp.matrix(gen.A(k, x, mp.mpf(0)))
        dy = mp.lu_solve(A, Hv)
        y = [y[i] - dy[i] for i in range(9)]
        if mp.norm(dy) < mp.mpf(10) ** (-mp.mp.dps + 8): break
    return y


def lead_pair(A):
    E, V = mp.eig(A)
    cand = [j for j in range(len(E)) if mp.im(E[j]) > mp.mpf(10) ** (-mp.mp.dps // 2)]
    i = max(cand, key=lambda j: mp.re(E[j]))
    return E, V, i


def hopf(kon, Kd, Dg, dps=40, tot=R.TOT):
    mp.mp.dps = dps
    k = gen.kvec(kon, Kd, mp.mpf)
    y = setup(kon, Kd, Dg, tot)

    def re_at(D):
        nonlocal y
        y = steady(k, y, D, tot)
        A = mp.matrix(gen.A(k, gen.xof(y, D, tot, mp.mpf(0)), mp.mpf(0)))
        E, V, i = lead_pair(A)
        return mp.re(E[i])
    D0, D1 = mp.mpf(Dg) - mp.mpf('1e-3'), mp.mpf(Dg) + mp.mpf('1e-3')
    f0, f1 = re_at(D0), re_at(D1)
    for _ in range(60):
        D2 = D1 - f1 * (D1 - D0) / (f1 - f0)
        D0, f0 = D1, f1
        D1, f1 = D2, re_at(D2)
        if abs(D1 - D0) < mp.mpf(10) ** (-dps + 10): break
    D = D1
    y = steady(k, y, D, tot)
    x = gen.xof(y, D, tot, mp.mpf(0))
    A = mp.matrix(gen.A(k, x, mp.mpf(0)))
    E, V, i = lead_pair(A)
    w = mp.im(E[i])
    q = V[:, i]
    q = q / mp.sqrt(sum(abs(q[j]) ** 2 for j in range(9)))
    At = A.T
    El, Vl = mp.eig(At)
    j = min(range(9), key=lambda t: abs(El[t] + 1j * w))      # A^T p = -i w p
    p = Vl[:, j]
    s = sum(mp.conj(p[t]) * q[t] for t in range(9))
    p = p / mp.conj(s)                                          # conj(p).q = 1
    z = mp.mpc(0)
    Bf = lambda u, v: mp.matrix(gen.B(k, list(u), list(v), z))
    qb = mp.matrix([mp.conj(v) for v in q])
    a = mp.lu_solve(A, Bf(q, qb))                               # A^{-1} B(q, qbar)
    b = mp.lu_solve(2j * w * mp.eye(9) - A, Bf(q, q))          # (2iw - A)^{-1} B(q, q)
    t1 = Bf(q, a); t2 = Bf(qb, b)
    pair = lambda u: sum(mp.conj(p[t]) * u[t] for t in range(9))
    l1 = mp.re(-2 * pair(t1) + pair(t2)) / (2 * w)
    # dRe/dD by central difference
    h = mp.mpf('1e-8')
    dre = (re_at(D + h) - re_at(D - h)) / (2 * h)
    others = sorted([E[t] for t in range(9) if t != i and abs(E[t] - mp.conj(E[i])) > 1e-20], key=lambda e: -mp.re(e))
    return dict(D=D, omega=w, period_min=2 * mp.pi / w / 60, l1=l1, dRe_dD=dre, next_eig=others[0],
                min_conc=min(x))


if __name__ == '__main__':
    kon, Kd, Dg = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3])
    dps = int(sys.argv[4]) if len(sys.argv) > 4 else 40
    r = hopf(kon, Kd, Dg, dps)
    print('kon=%g Kd=%g' % (kon, Kd))
    for kk, v in r.items():
        print('   %-10s %s' % (kk, mp.nstr(v, 22)))
