"""The same quantities as lib/dfc_face.py, evaluated modulo p at a point from builder 2 (numeric, no flint).
The formulas are typed here a second time on purpose."""
import os, sys
from math import comb
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from lib import builder2_modp as B2

V10 = ['c0', 'c1', 'hMp', 'hMpp', 'hE', 'hF', 'hME', 'hMpE', 'hMppF', 'hMpF']


def values(pt, p):
    xs = [pt[v] for v in V10]
    r, D = B2.rD_mod('DFC', xs[:2], xs[2:], p)
    inv = lambda u: pow(u % p, p - 2, p)
    ic0 = inv(pt['c0'])
    Dh = {k: D[k] * ic0 % p for k in range(1, 6)}
    assert Dh[1] == 1
    hE = (r[1] - Dh[2]) * ic0 % p; m1 = (r[2] - Dh[3]) * ic0 % p; m2 = (r[3] - Dh[4]) * ic0 % p
    m3 = (r[4] - Dh[5]) * ic0 % p; m4 = r[5] * ic0 % p
    assert hE == pt['hE'] % p, 'M0 leading coefficient is not hE'

    def mul(a, b):
        o = [0] * (len(a) + len(b) - 1)
        for i, u in enumerate(a):
            for j, v in enumerate(b):
                o[i + j] = (o[i + j] + u * v) % p
        return o
    Dho = [Dh[5], -Dh[3], 1]; ph = [-Dh[4], Dh[2]]; M0e = [m4, -m2, hE]; M0o = [m3, -m1]
    A1 = mul(Dho, M0e); A2 = mul([0, 1], mul(ph, M0o)) + [0]
    PII = [(u - v) % p for u, v in zip(A1, A2)]
    D2, D4 = Dh[2], Dh[4]
    Q = [sum(comb(j, k) * PII[j] * pow(D4, j - k, p) * pow(D2, 4 - j, p) for j in range(k, 5)) % p for k in range(5)]
    G = (D4 * D4 - r[2] * D2 * D4 + r[4] * D2 * D2) % p
    Gv = (r[2] * D2 - 2 * D4) % p
    kap = (Gv * Gv - G) % p
    out = dict(Q0=Q[0], Q1=Q[1], Q2=Q[2], Q3=Q[3], Q4=Q[4], GB0=G, Gv=Gv, kap=kap,
               T0=(m3 * D2 - m1 * D4) % p, L=(pt['hF'] * pt['hMpF'] - pt['hMp'] * pt['hMpE']) % p,
               H3h=(D2 * Dh[3] * D4 - D4 * D4 - D2 * D2 * Dh[5]) % p,
               Nz=(-(hE * D4 * D4 - m2 * D4 * D2 + m4 * D2 * D2)) % p)
    out['U2'] = (G * Q[2] + Gv * Q[1]) % p
    out['U2p'] = (Q[2] + Gv * Q[3]) % p
    out['W4p'] = (Q[1] + Gv * Q[2] + kap * Q[3]) % p
    out['W1'] = (G * Q[1] + Gv * Q[0]) % p
    out['W3'] = (G * out['U2'] + kap * Q[0]) % p
    out['r'] = r; out['D'] = D
    return out
