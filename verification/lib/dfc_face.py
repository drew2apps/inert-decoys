"""Polynomials of the face inequalities for DFC (decoy on M), derived from builder 1.

Notation (variables c0, c1, hMp, hMpp, hE, hF, hME, hMpE, hMppF, hMpF; lex order):
  D_k = c0 * Dh_k;  M0 = (r~ - s*Dh1)/c0 with coefficients hE, m1..m4;
  P(x) = Dho(x) M0e(x) - x ph(x) M0o(x)   (x = w^2), with Dho = x^2 - Dh3 x + Dh5, ph = Dh2 x - Dh4,
         M0e = hE x^2 - m2 x + m4, M0o = -m1 x + m3;
  Q(y) = Dh2^4 P(z + y/Dh2), z = Dh4/Dh2, Q = Q0 + Q1 y + ... + Q4 y^4;
  GB0 = Dh2^2 B_r(z) = Dh4^2 - r2 Dh2 Dh4 + r4 Dh2^2,  Gv = r2 Dh2 - 2 Dh4,  kappa = Gv^2 - GB0,
  T0 = m3 Dh2 - m1 Dh4,  L = hF hMpF - hMp hMpE,
  U2 = GB0 Q2 + Gv Q1,  U2' = Q2 + Gv Q3,  W4' = Q1 + Gv Q2 + kappa Q3,  W1 = GB0 Q1 + Gv Q0,  W3 = GB0 U2 + kappa Q0;
  H3h = Dh2 Dh3 Dh4 - Dh4^2 - Dh2^2 Dh5,  Nz = -(hE Dh4^2 - m2 Dh4 Dh2 + m4 Dh2^2),  V = r3 Dh2 - 2 r1 Dh4,
  Dz = -(r5 Dh2^2 - r3 Dh2 Dh4 + r1 Dh4^2).
"""
import os, sys
from math import comb
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from lib import builder

V10 = ['c0', 'c1', 'hMp', 'hMpp', 'hE', 'hF', 'hME', 'hMpE', 'hMppF', 'hMpF']


def xmul(a, b, zero):
    out = [zero] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            out[i + j] = out[i + j] + u * v
    return out


def exdiv(p, q):
    qq, rr = divmod(p, q)
    assert rr == 0, 'not exact'
    return qq


def derive(need=('U2', 'U2p', 'W4p', 'W1')):
    ctx, names, r, D = builder.build('DFC')
    assert names == V10
    g = dict(zip(V10, ctx.gens()))
    zero = ctx.from_dict({})
    one = zero + 1
    c0 = g['c0']
    P = dict(ctx=ctx, g=g, r=r, D=D)
    Dh = {k: exdiv(D[k], c0) for k in range(1, 6)}
    assert Dh[1] == 1
    hE = exdiv(r[1] - Dh[2], c0); m1 = exdiv(r[2] - Dh[3], c0); m2 = exdiv(r[3] - Dh[4], c0)
    m3 = exdiv(r[4] - Dh[5], c0); m4 = exdiv(r[5], c0)
    assert hE == g['hE'], 'leading coefficient of M0 is not the variable hE'
    Dho = [Dh[5], -Dh[3], one]; ph = [-Dh[4], Dh[2]]
    M0e = [m4, -m2, hE]; M0o = [m3, -m1]
    A1 = xmul(Dho, M0e, zero); A2 = xmul([zero, one], xmul(ph, M0o, zero), zero) + [zero]
    PII = [u - v for u, v in zip(A1, A2)]
    # identity: W = D(x) Delta_o(x) - x p(x) B_r(x) built from the full r, D equals c0^2 P
    Dx = [r[5], -r[3], r[1]]; Br = [r[4], -r[2], one]; Do = [D[5], -D[3], D[1]]; pp = [-D[4], D[2]]
    W = [u - v for u, v in zip(xmul(Dx, Do, zero), xmul([zero, one], xmul(pp, Br, zero), zero) + [zero])]
    P['W_eq_c0sqP'] = all(W[i] == c0 * c0 * PII[i] for i in range(5))
    D2, D4 = Dh[2], Dh[4]
    Q = []
    for k in range(5):
        acc = zero
        for j in range(k, 5):
            acc = acc + comb(j, k) * PII[j] * D4 ** (j - k) * D2 ** (4 - j)
        Q.append(acc)
    G = D4 * D4 - r[2] * D2 * D4 + r[4] * D2 * D2
    Gv = r[2] * D2 - 2 * D4
    kap = Gv * Gv - G
    P.update(Dh=Dh, hE=hE, m1=m1, m2=m2, m3=m3, m4=m4, PII=PII, Q=Q, Q0=Q[0], Q1=Q[1], Q2=Q[2], Q3=Q[3], Q4=Q[4],
             GB0=G, Gv=Gv, kap=kap, T0=m3 * D2 - m1 * D4, L=g['hF'] * g['hMpF'] - g['hMp'] * g['hMpE'],
             H3h=D2 * Dh[3] * D4 - D4 * D4 - D2 * D2 * Dh[5], Nz=-(hE * D4 * D4 - m2 * D4 * D2 + m4 * D2 * D2),
             V=r[3] * D2 - 2 * r[1] * D4, Dz=-(r[5] * D2 * D2 - r[3] * D2 * D4 + r[1] * D4 * D4))
    need = set(need)
    if 'W3' in need:
        need.add('U2')
    if 'U2' in need:
        P['U2'] = G * Q[2] + Gv * Q[1]
    if 'U2p' in need:
        P['U2p'] = Q[2] + Gv * Q[3]
    if 'W4p' in need:
        P['W4p'] = Q[1] + Gv * Q[2] + kap * Q[3]
    if 'W1' in need:
        P['W1'] = G * Q[1] + Gv * Q[0]
    if 'W3' in need:
        P['W3'] = G * P['U2'] + kap * Q[0]
    return P


def poly_from_json(ctx, d):
    return ctx.from_dict({tuple(int(t) for t in k.split(',')): int(v) for k, v in d.items()})
