"""Interval certification of the Hopf *non-degeneracy* conditions, on top of certify.py.

certify.verify_hopf_point proves: there is exactly one (x, D, u, omega) in a box with
F(x) = 0, the totals fixed, A u = i omega u, c.u = 1, omega enclosed away from 0.
That alone does not give a Hopf bifurcation.  This module certifies the rest, in Arb
ball arithmetic, at the *same* enclosed point:

  (N0) positivity          -- every enclosed concentration is provably > 0.
  (N1) no other eigenvalue on the imaginary axis, and the pair +-i*omega is simple:
       the characteristic polynomial p(z) = det(z I - A) is computed with interval
       coefficients (Faddeev-LeVerrier), divided by the exact factor (z^2 + omega^2),
       and the quotient q (degree d-2) is shown to be Hurwitz-stable by a certified
       Routh-Hurwitz test (all leading principal minors of the Hurwitz matrix > 0).
       Hurwitz-stable q  =>  the other d-2 eigenvalues have Re < 0, hence no other
       eigenvalue on the axis and (since q(+-i omega) != 0) the pair is algebraically
       simple.  The division's remainder is checked to contain 0, which it must.
  (N2) transversality      -- d Re lambda / d D_T enclosed away from 0.  Along the
       branch, dx/dD solves the same 13x13 system Krawczyk already used, with right
       hand side e_decoy; then dA/dD acting on u is (V^T V)^{-1} V^T B(dx/dD, V u),
       and d lambda / dD = (r . (dA/dD) u) / (r . u) with r the left eigenvector
       (r^T A = lambda r^T, bilinear pairing -- the convention fixed in certify.py).

All linear solves are Arb's rigorous ones.  Every number returned is an enclosure.

Usage: python3 -I nondeg.py            (headline design + a few clean points)
"""
import json
import os
import sys

import flint

H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, H)
import certify as C  # noqa: E402

arb = C.arb


# ---------------------------------------------------------------- helpers
def charpoly(A):
    """Faddeev-LeVerrier: coefficients of det(z I - A) = z^d + c1 z^(d-1) + ... + cd,
    as a list [1, c1, ..., cd] of balls.  A is an arb_mat."""
    d = A.nrows()
    I = C._eye(d)
    M = flint.arb_mat(d, d)
    coeffs = [arb(1)]
    for k in range(1, d + 1):
        if k == 1:
            M = flint.arb_mat(A)
        else:
            M = A * (M + coeffs[-1] * I)
        tr = sum((M[i, i] for i in range(d)), arb(0))
        coeffs.append(-tr / arb(k))
    return coeffs


def divide_by_quadratic(p, w2):
    """Divide p(z) = sum p_i z^(n-i) by (z^2 + w2).  Returns (quotient, remainder)."""
    n = len(p) - 1
    q = [arb(0)] * (n - 1)
    r = list(p)
    for i in range(n - 1):
        q[i] = r[i]
        r[i + 2] = r[i + 2] - q[i] * w2
    return q, [r[n - 1], r[n]]


def hurwitz_ok(q):
    """Certified Routh-Hurwitz: True if every root of q has Re < 0 (provably)."""
    n = len(q) - 1
    a = list(q)
    if not bool(a[0] > 0):
        a = [-v for v in a]
    if not bool(a[0] > 0):
        return False, 'leading coefficient not provably nonzero'
    # necessary condition, cheap
    for i, v in enumerate(a):
        if not bool(v > 0):
            return False, 'coefficient %d not provably positive' % i
    # Hurwitz matrix H[i][j] = a_{2i - j + 1}
    Hm = [[arb(0)] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            idx = 2 * (i + 1) - (j + 1)
            if 0 <= idx <= n:
                Hm[i][j] = a[idx]
    dets = []
    for k in range(1, n + 1):
        sub = flint.arb_mat([[Hm[i][j] for j in range(k)] for i in range(k)])
        dk = sub.det()
        dets.append(dk)
        if not bool(dk > 0):
            return False, 'Hurwitz minor %d not provably positive (%s)' % (k, dk.str(8))
    return True, dets


def _bilinear(u, v):
    return sum((u[i] * v[i] for i in range(len(u))), flint.acb(0))


# ---------------------------------------------------------------- the certificate
def certify_point(net, hp, ET, MT, FT, verbose=True):
    """hp = output of certify.verify_hopf_point.  Returns a dict of certified facts."""
    out = {}
    x = hp['x']
    Dv = hp['D']
    u = hp['u']
    w = hp['omega']
    n, d = net.n, len(net.V)

    # (N0) positivity
    pos = all(bool(v > 0) for v in x)          # decided in Arb
    out['positivity'] = bool(pos)
    out['min_state_lower_bound'] = min(float(v.mid()) - float(v.rad()) for v in x)

    # reduced Jacobian at the enclosed state
    A, V = C.reduced_jacobian(net, x)

    # (N1) spectrum off the axis
    p = charpoly(A)
    q, rem = divide_by_quadratic(p, w * w)
    rem_ok = all(v.contains(0) for v in rem)   # consistency only; not needed for rigour
    ok, info = hurwitz_ok(q)
    out['charpoly_remainder_contains_0'] = bool(rem_ok)
    out['remaining_factor_hurwitz'] = bool(ok)
    out['hurwitz_note'] = (info if isinstance(info, str) else
                           'all %d leading minors certified > 0' % len(info))
    out['simple_pair'] = bool(ok and rem_ok)
    out['no_other_axis_eigenvalue'] = bool(ok and rem_ok)

    # (N2) transversality
    # dx/dD from the steady-state system (V^T F, W x - T) differentiated in D
    Vt = [[arb(c) for c in v] for v in net.V]
    Jm = net.J(x)
    rows = []
    for a2 in range(d):
        rows.append([sum((Vt[a2][i] * Jm[i][c] for i in range(n)), arb(0)) for c in range(n)])
    for a2 in range(4):
        rows.append([arb(net.W[a2][c]) for c in range(n)])
    rhs = [arb(0)] * (d + 3) + [arb(1)]
    dxdD = flint.arb_mat([[v for v in r] for r in rows]).solve(
        flint.arb_mat([[v] for v in rhs]))
    dxdD = [dxdD[i, 0] for i in range(n)]

    # left eigenvector r of A for lambda = i*omega:  r^T A = lambda r^T
    Ac = flint.acb_mat(A)
    At = flint.acb_mat([[Ac[j, i] for j in range(d)] for i in range(d)])
    Amid = flint.acb_mat([[At[i, j].mid() for j in range(d)] for i in range(d)])
    E, Rm = Amid.eig(right=True, nonstop=True)
    want = float(w.mid())
    i0 = min(range(len(E)), key=lambda i: abs(float(E[i].imag.mid()) - want)
             + abs(float(E[i].real.mid())))
    vp = C.verify_eigenpair(At, [Rm[r, i0].mid() for r in range(d)], E[i0].mid())
    if vp is None:
        out['transversality'] = None
        out['transversality_note'] = 'left eigenpair not verified'
        return out
    r, lam_r = vp
    if not lam_r.overlaps(flint.acb(0, w)):
        out['transversality'] = None
        out['transversality_note'] = 'verified left eigenvalue is not i*omega'
        return out
    # (dA/dD) u = (V^T V)^{-1} V^T B(dx/dD, V u)
    lu = [sum((flint.acb(V[i, c]) * u[c] for c in range(d)), flint.acb(0)) for i in range(n)]
    Bv = net.B([flint.acb(v) for v in dxdD], lu)
    Vc = flint.acb_mat(V)
    VtV = flint.acb_mat(V.transpose() * V)
    s = VtV.solve(Vc.transpose() * flint.acb_mat([[v] for v in Bv]))
    dAu = [s[c, 0] for c in range(d)]
    num = _bilinear(r, dAu)
    den = _bilinear(r, u)
    if not (C.excl0(den.real) or C.excl0(den.imag)):
        out['transversality'] = None
        out['transversality_note'] = 'normalisation pairing contains 0'
        return out
    dlam = num / den
    out['dRe_lambda_dD'] = dlam.real.str(12)
    out['dIm_lambda_dD'] = dlam.imag.str(12)
    out['transversality'] = bool(C.excl0(dlam.real))
    out['transversality_sign'] = ('+' if float(dlam.real.mid()) > 0 else '-')
    if verbose:
        print('   positivity          :', out['positivity'],
              '(min state >= %.4g)' % out['min_state_lower_bound'])
        print('   remainder contains 0:', out['charpoly_remainder_contains_0'])
        print('   remaining factor Hurwitz-stable:', out['remaining_factor_hurwitz'],
              '--', out['hurwitz_note'])
        print('   dRe(lambda)/dD_T    :', out['dRe_lambda_dD'],
              '-> transversality', out['transversality'])
    return out


# ---------------------------------------------------------------- driver
def run(X, kon_M, Kd, ET, MT, FT, D0, omega0, label=''):
    net = C.Net(X, *C.binder_rates(kon_M, Kd))
    print('== %s  X=%s kon=%.3g Kd=%g  totals=%g/%g/%g' % (label, X, kon_M, Kd, ET, MT, FT),
          flush=True)
    # seed: a point steady state and eigenvector from the double-precision side
    sys.path.insert(0, os.path.join(H, '..', '..', 'studies', 'design'))
    import numpy as np
    import pacont as P
    m = P.Model(X, kon_M, Kd, ET, MT, FT)
    y = np.concatenate([np.zeros(m.n), [D0]])
    xs = P.decoy_free_state(m)
    r = P.branch(m, xs[0], D0=1e-9, Dmax=D0 * 1.05, ds=20.0, ds_max=50.0)
    cand = [e for e in r['events'] if e['kind'] == 'hopf' and abs(e['D'] - D0) < 1.0]
    if not cand:
        print('   no double-precision Hopf near D0 =', D0)
        return None
    e = cand[0]
    xg = np.array(e['x'])
    A = m.A(xg)
    ev, R = np.linalg.eig(A)
    i = int(np.argmin(np.abs(ev - 1j * e['omega'])))
    qg = R[:, i] / np.linalg.norm(R[:, i])
    # map the orthonormal-basis eigenvector into certify.py's rational basis
    Vo = m.V                                   # n x d orthonormal
    Vr = np.array([[float(c) for c in v] for v in net.V]).T   # n x d rational
    u0 = np.linalg.lstsq(Vr, Vo @ qg, rcond=None)[0]
    u0 = u0 / np.linalg.norm(u0)
    hp = C.verify_hopf_point(net, ET, MT, FT, xg.tolist(), e['D'], u0, e['omega'])
    if hp is None:
        print('   verify_hopf_point FAILED')
        return None
    print('   D_T* =', hp['D'].str(20), ' omega =', hp['omega'].str(20))
    l1 = C.l1_at_hopf(net, hp)
    if l1 is not None:
        print('   l1 =', l1['l1'].str(12), '(certified sign:',
              ('<0' if float(l1['l1'].mid()) < 0 else '>0'),
              'excludes 0:', C.excl0(l1['l1']), ')')
    nd = certify_point(net, hp, ET, MT, FT)
    nd.update(label=label, X=X, kon=kon_M, Kd=Kd, totals=[ET, MT, FT],
              D_T=hp['D'].str(20), omega=hp['omega'].str(20),
              period_min=float(2 * 3.141592653589793 / float(hp['omega'].mid()) / 60),
              l1=(l1['l1'].str(12) if l1 else None),
              l1_excludes_0=(bool(C.excl0(l1['l1'])) if l1 else None),
              l1_sign=((('-' if float(l1['l1'].mid()) < 0 else '+')) if l1 else None))
    return nd


POINTS = [
    # label, X, kon, Kd, totals, D0 (from the fold-aware continuation), omega
    ('headline', 'Mp_MAPKK', 1.6e5, 5.66, (6928., 5416., 1338.), 9109.912548, 0.0035995415),
    ('headline-upper', 'Mp_MAPKK', 1.6e5, 5.66, (6928., 5416., 1338.), 9603.419833, 0.0054401761),
    ('slow-super', 'Mp_MAPKK', 1.6e4, 22.12, (6928., 5416., 1338.), 20810.66845, 0.00213819),
    ('slow-sub', 'Mp_MAPKK', 1.6e4, 2.395, (6928., 5416., 1338.), 6604.16592, 0.000675151),
    ('slow-12', 'Mp_MAPKK', 1.6e4, 12.0, (6928., 5416., 1338.), 13490.6, 0.001546),
    ('slow-sub-upper', 'Mp_MAPKK', 1.6e4, 2.395, (6928., 5416., 1338.), 7653.562072, 0.0),
]


def main():
    out = []
    for lab, X, kon, Kd, tot, D0, w0 in POINTS:
        r = run(X, kon, Kd, tot[0], tot[1], tot[2], D0, w0, label=lab)
        if r:
            out.append(r)
    json.dump(out, open(os.path.join(H, 'nondeg.json'), 'w'), indent=1)
    print('wrote nondeg.json')


if __name__ == '__main__':
    main()
