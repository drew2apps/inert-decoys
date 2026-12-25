"""earlier study `decoy-criterion` driver. python q_run.py NET [nsamples] [seed] [--write]
For every species X of NET: how often (among sampled stable core steady states) the quadrant criterion says that SOME
inert binder X + Z <-> XZ gives an imaginary pair, and one exact rational Hopf witness per X, verified on the full
extended Jacobian built from the reactions (not from the formula):
 exact steady state; chi_ext == l * ((l+beta) p + alpha l r_X) (Theorem Q1); (l^2 + w^2) | chi_ext; the other roots
 stable (Hurwitz minors > 0, Liu); transversality number != 0; rational vectors u, v with J u = -w v, J v = w u.
"""
import json, os, sys, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import numpy as np
from qlib import *


def state(rng, sp, cyc, span=6):
    x = [Fr(2) ** rng.randint(-span, span) for _ in sp]
    c = [Fr(2) ** rng.randint(-span, span) for _ in cyc]
    return x, c


def candidates(Jf, i):
    """float proposal: (margin, w) with Phi(iw) deepest in the open second quadrant."""
    ev = np.linalg.eigvals(Jf)
    sc = np.abs(ev).max()
    nz = ev[np.abs(ev) > 1e-9 * sc]
    sad = bool((nz.real >= 0).any())                    # core state not stable on its class (saddle)
    pf = np.poly(Jf)
    rf = np.poly(np.delete(np.delete(Jf, i, 0), i, 1))
    w = np.geomspace(0.03 * np.abs(nz).min(), 30 * sc, 500)
    ph = np.polyval(pf, 1j * w) / (1j * w * np.polyval(rf, 1j * w))
    m = np.minimum(-ph.real, ph.imag) / np.abs(ph)
    j = int(np.argmax(m))
    return float(m[j]), float(w[j]), sad


def verify(name, X, x, c, wq):
    sp, rx, cyc = NETS[name]
    N, Y = matrices(sp, rx)
    v = fluxes(cyc, c, len(rx))
    k = [v[r] / np.prod([x[s] ** Y[s][r] for s in range(len(sp))]) for r in range(len(rx))]
    J = jac(N, Y, v, x)
    i = sp.index(X)
    p, r = charpoly(J), charpoly(minor(J, i))
    re, im = phi(p, r, wq)
    if not (re < 0 and im > 0):
        return None
    beta = wq * (-re) / im
    alpha = im * (beta * beta + wq * wq) / wq
    kon, koff = beta / (2 * x[i]), beta / 2
    z = alpha / kon
    xz = kon * x[i] * z / koff
    sp2, rx2 = extend(sp, rx, X)
    N2, Y2 = matrices(sp2, rx2)
    x2, v2, k2 = x + [z, xz], v + [kon * x[i] * z, koff * xz], k + [kon, koff]
    assert all(sum(N2[a][b] * v2[b] for b in range(len(rx2))) == 0 for a in range(len(sp2)))      # exact steady state
    J2 = jac(N2, Y2, v2, x2)
    chi = charpoly(J2)
    F = q1_poly(p, r, alpha, beta)
    q1 = (chi == [Fr(0)] + F)                                                                    # Theorem Q1, exact
    m = next(a for a, cf in enumerate(chi) if cf != 0)
    g, rem = polydiv(chi[m:], [wq * wq, Fr(0), Fr(1)])
    div = all(e == 0 for e in rem)
    Hm = hurwitz_minors(g)
    liu = all(h > 0 for h in Hm) and all(cf > 0 for cf in g)
    dF = [kk * cf for kk, cf in enumerate(F)][1:]
    nr, ni = at_iw([Fr(0)] + list(r), wq)                                                        # l r(l) at iw
    dr, di = at_iw(dF, wq)
    trans = -(nr * dr + ni * di) / (dr * dr + di * di)                                           # Re dl/dalpha
    u, vv = kernel_vector(J2, wq)
    n2 = len(sp2)
    eig = all(sum(J2[a][b] * u[b] for b in range(n2)) == -wq * vv[a] and sum(J2[a][b] * vv[b] for b in range(n2)) == wq * u[a] for a in range(n2))
    f = lambda L: [str(e) for e in L]
    return dict(net=name, X=X, species=sp2, reactions=rx2, k=f(k2), x=f(x2), omega=str(wq), alpha=str(alpha), beta=str(beta),
                kon=str(kon), koff=str(koff), Z_free=str(z), XZ=str(xz), Z_bound_fraction=float(xz / (xz + x[i])),
                q1_exact=q1, divisible=div, liu=liu, transversality=str(trans), eig_exact=eig, u=f(u), v=f(vv),
                ok=bool(q1 and div and liu and trans != 0 and eig))


def main():
    name = sys.argv[1]
    ns = int(sys.argv[2]) if len(sys.argv) > 2 and sys.argv[2].isdigit() else 2000
    seed = int(sys.argv[3]) if len(sys.argv) > 3 and sys.argv[3].isdigit() else 1
    sp, rx, cyc = NETS[name]
    N, Y = matrices(sp, rx)
    rng = random.Random(seed)
    stable = 0
    hits = {X: [] for X in sp}
    hs = {X: 0 for X in sp}
    for _ in range(ns):
        x, c = state(rng, sp, cyc)
        v = fluxes(cyc, c, len(rx))
        Jf = np.array(jac(N, Y, v, x), float)
        first = True
        for i, X in enumerate(sp):
            cd = candidates(Jf, i)
            if first:
                stable += (not cd[2])
                first = False
            if cd[0] > 1e-3:
                hits[X].append((cd[0], cd[1], x, c))
                hs[X] += (not cd[2])
    out = {}
    print('%s: %d samples, %d stable core states, %d saddles' % (name, ns, stable, ns - stable))
    for X in sp:
        w = None
        for mg, wf, x, c in sorted(hits[X], key=lambda t: -t[0])[:40]:
            for den in (4, 16, 64, 1024):
                wq = Fr(wf).limit_denominator(den)
                if wq > 0:
                    w = verify(name, X, x, c, wq)
                    if w and w['ok']:
                        break
                    w = None
            if w:
                break
        out[X] = w
        print('  X = %-5s fires at %4d stable, %4d saddle states; exact witness: %s' % (
            X, hs[X], len(hits[X]) - hs[X],
            ('omega=%s alpha=%s beta=%s  Z bound fraction of X-pool %.4f' % (w['omega'], w['alpha'], w['beta'], w['Z_bound_fraction'])) if w else 'none'))
    if '--write' in sys.argv:
        json.dump(out, open('witness_%s.json' % name, 'w'), indent=1)


if __name__ == '__main__':
    main()
