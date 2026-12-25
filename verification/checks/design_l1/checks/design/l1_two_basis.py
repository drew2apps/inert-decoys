"""The two-basis check for l1, in code .

l1's *sign* is an invariant of the bifurcation; its magnitude is not (it changes by a
positive factor under a change of basis of the stoichiometric subspace and under a
rescaling of the eigenvector).  An adjoint-pairing error --
conjugating the left eigenvector of A^T -- produces a *basis-dependent* answer, so
recomputing l1 in a second basis and comparing signs is the test that catches it.

Here the same certified Hopf point is used twice:
  basis A: certify.py's rational kernel basis V (RREF of ker W);
  basis B: V U with U a unimodular integer matrix, so B is a different integer basis
           of the same subspace (det U = 1, so no degeneracy is introduced);
  basis C: an orthonormal basis (double precision, studies/design/pacont.py),
           which also uses an independently written l1 implementation.
All three must agree in sign, and the two Arb enclosures must exclude 0.

Usage: python3 -I l1_two_basis.py
"""
import json
import os
import sys
from fractions import Fraction

import flint

H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, H)
sys.path.insert(0, os.path.join(H, '..', '..', 'studies', 'design'))
import certify as C  # noqa: E402
import nondeg as ND  # noqa: E402


def reversed_kernel_basis(net):
    """A second *exact* rational basis of ker W: the RREF kernel basis computed with the
    species order reversed, so different columns are pivots.  Same subspace, different
    basis, and as well conditioned as the first (no near-degenerate combinations)."""
    n = net.n
    perm = list(range(n))[::-1]
    Wp = [[row[perm[j]] for j in range(n)] for row in net.W]
    saved_W, saved_n = net.W, net.n
    net.W = Wp
    basis_p = net._kernel_basis()
    net.W = saved_W
    out = []
    for v in basis_p:
        w = [Fraction(0)] * n
        for j in range(n):
            w[perm[j]] = v[j]
        out.append(w)
    return out


def run_case(lab, X, kon_M, Kd, totals, D0, w0):
    import numpy as np
    import pacont as P
    kon, koff = C.binder_rates(kon_M, Kd)
    net = C.Net(X, kon * (Fraction(101, 100) if os.environ.get('L1_PLANT') == 'kon' else 1), koff)
    m = P.Model(X, kon_M, Kd, *totals)
    xs = P.decoy_free_state(m)
    r = P.branch(m, xs[0], D0=1e-9, Dmax=D0 * 1.05, ds=20.0, ds_max=50.0)
    e = [q for q in r['events'] if q['kind'] == 'hopf' and abs(q['D'] - D0) < 1.0][0]
    xg = np.array(e['x'])
    A = m.A(xg)
    ev, R = np.linalg.eig(A)
    i = int(np.argmin(np.abs(ev - 1j * e['omega'])))
    qg = R[:, i] / np.linalg.norm(R[:, i])
    # basis C: orthonormal, double precision, independent implementation
    l1_C, _ = P.l1_of(m, xg, qg, e['omega'])
    res = dict(label=lab, X=X, kon=kon_M, Kd=Kd, D_T=e['D'], omega=e['omega'],
               l1_orthonormal_double=l1_C)
    Vo = m.V
    for tag, Vb in (('rational', net.V), ('reversed', reversed_kernel_basis(net))):
        net.V = Vb
        Vr = np.array([[float(c) for c in v] for v in Vb]).T
        u0 = np.linalg.lstsq(Vr, Vo @ qg, rcond=None)[0]
        u0 = u0 / np.linalg.norm(u0)
        hp = C.verify_hopf_point(net, totals[0], totals[1], totals[2],
                                 xg.tolist(), e['D'], u0, e['omega'])
        if hp is None:
            res['l1_' + tag] = None
            continue
        l1 = C.l1_at_hopf(net, hp)
        res['l1_' + tag] = (l1['l1'].str(12) if l1 else None)
        res['l1_' + tag + '_excludes_0'] = (bool(C.excl0(l1['l1'])) if l1 else None)
        res['l1_' + tag + '_sign'] = ((('-' if float(l1['l1'].mid()) < 0 else '+'))
                                      if l1 else None)
        res['D_T_' + tag] = hp['D'].str(20)
    signs = {res.get('l1_rational_sign'), res.get('l1_reversed_sign'),
             ('-' if l1_C < 0 else '+')}
    res['signs_agree'] = (len(signs - {None}) == 1
                          and res.get('l1_rational_excludes_0') is True
                          and res.get('l1_reversed_excludes_0') is True)
    print('%-14s l1: rational %s | reversed-basis %s | orthonormal(double) %+.4e  -> agree: %s'
          % (lab, res.get('l1_rational'), res.get('l1_reversed'), l1_C, res['signs_agree']),
          flush=True)
    return res


def main():
    out = [run_case(lab, X, kon, Kd, tot, D0, w0)
           for lab, X, kon, Kd, tot, D0, w0 in ND.POINTS]
    ok = all(r['signs_agree'] for r in out)
    json.dump(dict(all_signs_agree=ok, cases=out),
              open(os.environ.get('L1_OUT', os.path.join(H, 'l1_two_basis.json')), 'w'), indent=1)
    print('all signs agree:', ok)
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
