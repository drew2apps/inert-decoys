"""Closed-form threshold eps0 of Theorem A (THEOREM_EXPLICIT.md), evaluated in exact rational arithmetic.

Input: binding a_i, unbinding b_i >= 0, catalytic (k1, k2, l2, l1), S_T, c = F_T/E_T.  All constants below are the
closed-form bounds of Lemma 3 (no numerics).  Usage: python3 -I formula.py [paper|mild]
"""
import sys
from fractions import Fraction as Fr


def eps0_formula(a, b, k, S, c, verbose=False):
    a = [Fr(x) for x in a]; b = [Fr(x) for x in b]; k = [Fr(x) for x in k]; S = Fr(S); c = Fr(c)
    A1, A2, A3, A4 = [ai * S for ai in a]
    k1, k2, l2, l1 = k
    kap1, kap2, lam2, lam1 = b[0] + k1, b[1] + k2, b[2] + l2, b[3] + l1
    K1, K2, L2, L1 = kap1 / A1, kap2 / A2, lam2 / A3, lam1 / A4          # Michaelis constants / S_T
    kapE, kapF = min(kap1, kap2), min(lam1, lam2); kap = min(kapE, kapF)
    kbar = max(k1, k2, c * l1, c * l2)
    Abar = max(A1, A2, A3, A4)
    s0, s2 = 1 / K1 + 1 / K2, 1 / K2                  # |du|+|dv| for d/dX0, d/dX2 (kinase chain)
    t0, t2 = 1 / L1, 1 / L2 + 1 / L1                  # (phosphatase chain)
    SigK = s0 + s2 + t0 + t2                          # = 1/K1 + 2/K2 + 1/L2 + 2/L1
    ZE, ZF = 1 + max(1 / K1, 1 / K2), 1 + max(1 / L1, 1 / L2)
    beta = (k1 / K1 + k2 / K2) / ZE ** 2 + c * (l1 / L1 + l2 / L2) / ZF ** 2      # Lemma A
    rho_bar = 4 * (1 + c) * Abar + 2 * kbar * SigK                                 # sup N_f(rho)
    e_g = 6 * Abar * (1 + c)                                                       # sup ||Dg1||_{N_f}
    e_E2 = e_g + 2 * kbar * SigK                                                    # sup ||Dg1 - Dh C||_{N_f}
    d_R = 2 * kbar * max(s0 + t0, s2 + t2)                                          # sup ||DR||_1
    q1 = 4 * kbar * ((s0 + s2) ** 2 + (t0 + t2) ** 2) + 2 * e_E2 * SigK            # eps-part of the coupling Q
    qhat = 2 * Abar * rho_bar / kap + q1                                            # q <= eps*qhat on the tube
    theta = kbar / beta
    eSF = kap / (d_R + e_E2 + 2 * kbar + theta * qhat)                             # SF row of Lemma 5
    eFF = 2 * kap / (2 * e_E2 + qhat)                                               # FF row (projective norm)
    eps0 = min(eSF, eFF)
    if verbose:
        for nm, v in [('K1', K1), ('K2', K2), ('L2', L2), ('L1', L1), ('kappa', kap), ('kbar', kbar), ('Abar', Abar),
                      ('beta', beta), ('rho_bar', rho_bar), ('q1', q1), ('qhat', qhat), ('theta', theta),
                      ('eps_SF', eSF), ('eps_FF', eFF), ('eps0', eps0)]:
            print(f'{nm:8s} = {float(v):.6g}')
    return eps0


PRESETS = {
    'paper': dict(a=(2, 1, Fr(1, 2), 16), b=(0, 0, 0, 0), k=(1, Fr(1, 4), Fr(1, 8), 4), S=Fr(85, 4), c=Fr(3, 8)),
    'mild': dict(a=(1, 1, 1, 1), b=(1, 1, 1, 1), k=(1, 1, 1, 1), S=1, c=1),
    'fold': dict(a=(2, 1, Fr(1, 2), 16), b=(0, 0, 0, 0), k=(1, Fr(1, 4), Fr(1, 8), 4),
                 S=Fr(85, 4) - Fr(8685742456, 10 ** 9), c=Fr(6) / (16 - Fr(8685742456, 10 ** 9))),
}

if __name__ == '__main__':
    name = sys.argv[1] if len(sys.argv) > 1 else 'paper'
    e = eps0_formula(**PRESETS[name], verbose=True)
    print('exact eps0 =', e, '~', float(e))
