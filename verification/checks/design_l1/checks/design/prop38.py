"""Prop. 3.8 (design), first certificate and the first Lyapunov coefficients, in Arb balls, on the exact model.

The model: BIOMD0000000026 with the binder X + Z <-> XZ on X = Mp_MAPKK; every published constant is the exact decimal
it is written as (certify.load_core, certify.binder_rates).  At each of the four points:
  * verify_hopf_point: Krawczyk test on the 33 real unknowns (x, D_T, u, omega) of the Hopf system; a success encloses
    the Hopf point itself (D_T* and omega in balls, the state in a box with positive concentrations);
  * nondeg.certify_point: char. polynomial of the reduced 9 x 9 Jacobian divided by z^2 + omega^2, the quotient
    Hurwitz (all minors > 0), and d Re(lambda)/dD_T enclosed away from 0 (left and right eigenvectors);
  * l1 by Kuznetsov's formula (certify.l1_at_hopf) after certifying that all nine eigenvalues of the ball matrix are
    simple with pairwise disjoint enclosures and that the verified left eigenvalue is i*omega; in two exact rational
    bases (RREF of ker W in two species orders).  l1 itself depends on the basis; l1 / ||V q||^2 does not, so the two
    enclosures of l1 / ||V q||^2 must overlap.
Writes PROP38_OUT (JSON).  usage: python3 -I prop38.py
Env: PROP38_PLANT=kon (kon x 1.01 in the certified network only), =formula (sign of the h11 term in l1 flipped);
PROP38_CONSTS=binary (the nearest-double conversion of the constants used before; for FINDING_PROP38 only).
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
from l1_two_basis import reversed_kernel_basis  # noqa: E402

TOT = (6928., 5416., 1338.)
# label, item point name, kon (M^-1 s^-1), Kd (nM), D_T guess, omega guess  (guesses from the double continuation)
POINTS = [('headline', 'onset', 1.6e5, 5.66, 9109.912548, 0.0035995415),
          ('headline-upper', 'upper', 1.6e5, 5.66, 9603.419833, 0.0054401761),
          ('slow-sub', 'b_onset', 1.6e4, 2.395, 6604.16592, 0.000675151),
          ('slow-sub-upper', 'b_restab', 1.6e4, 2.395, 7653.562072, 0.0)]


def ball(a, digits=30):
    return a.str(digits, radius=True)


def run_case(lab, name, kon_M, Kd, D0, w0):
    import numpy as np
    import pacont as P
    kon, koff = C.binder_rates(kon_M, Kd)
    if os.environ.get('PROP38_PLANT') == 'kon':
        kon = kon * Fraction(101, 100)
    net = C.Net('Mp_MAPKK', kon, koff)
    m = P.Model('Mp_MAPKK', kon_M, Kd, *TOT)
    xs = P.decoy_free_state(m)
    r = P.branch(m, xs[0], D0=1e-9, Dmax=D0 * 1.05, ds=20.0, ds_max=50.0)
    e = [q for q in r['events'] if q['kind'] == 'hopf' and abs(q['D'] - D0) < 1.0][0]
    xg = np.array(e['x'])
    ev, R = np.linalg.eig(m.A(xg))
    i = int(np.argmin(np.abs(ev - 1j * e['omega'])))
    qg = R[:, i] / np.linalg.norm(R[:, i])
    res = dict(label=lab, point=name, kon_M=kon_M, Kd=Kd, kon=str(kon), koff=str(koff),
               constants=os.environ.get('PROP38_CONSTS', 'decimal'))
    V0 = net.V
    for tag, Vb in (('rational', V0), ('reversed', reversed_kernel_basis(net))):
        net.V = Vb
        Vr = np.array([[float(c) for c in v] for v in Vb]).T
        u0 = np.linalg.lstsq(Vr, m.V @ qg, rcond=None)[0]
        u0 = u0 / np.linalg.norm(u0)
        hp = C.verify_hopf_point(net, TOT[0], TOT[1], TOT[2], xg.tolist(), e['D'], u0, e['omega'])
        if hp is None:
            res[tag] = dict(hopf_point=False)
            continue
        d = dict(hopf_point=True, D_T=ball(hp['D']), omega=ball(hp['omega']))
        if tag == 'rational':
            nd = ND.certify_point(net, hp, *TOT, verbose=False)
            d['nondeg'] = {k: nd.get(k) for k in ('positivity', 'remaining_factor_hurwitz', 'simple_pair',
                                                  'no_other_axis_eigenvalue', 'transversality',
                                                  'transversality_sign', 'dRe_lambda_dD', 'hurwitz_note',
                                                  'transversality_note')}
        l1 = C.l1_at_hopf(net, hp)
        if l1 is None:
            d['l1'] = None
        else:
            d.update(l1=ball(l1['l1'], 15), l1_per_q2=ball(l1['l1_per_q2'], 15),
                     l1_excludes_0=bool(C.excl0(l1['l1'])),
                     l1_sign=('-' if float(l1['l1'].mid()) < 0 else '+'),
                     separation=l1['separation'])
        res[tag] = d
    net.V = V0
    print('%-15s D_T %s | l1 rational %s, reversed %s | l1/|Vq|^2 %s / %s' % (
        lab, res['rational'].get('D_T'), res['rational'].get('l1'), res['reversed'].get('l1'),
        res['rational'].get('l1_per_q2'), res['reversed'].get('l1_per_q2')), flush=True)
    return res


def main():
    out = [run_case(*p) for p in POINTS]
    json.dump(dict(cases=out), open(os.environ.get('PROP38_OUT', os.path.join(H, 'prop38.json')), 'w'), indent=1)


if __name__ == '__main__':
    main()
