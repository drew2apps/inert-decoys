"""Prop. 3.8, a third computation that shares no code with checks/design or checks/design_l1 (mpmath, 60 digits;
not a certificate: floating point at 60 digits, used to cross-check the ball enclosures).

Own reaction list (typed again from the BIOMD0000000026 listing), own steady-state solver (F - W^T(Wx - T) = 0 in all
13 species), own Hopf location (secant on the real part of the critical pair, steps below 1e-45), and l1 by the
Hassard-Kazarinoff-Wan normal form in full species coordinates:
    c1 = i/(2w) (g20 g11 - 2|g11|^2 - |g02|^2/3) + g21/2,  l1 = Re c1 / w,
    g21 = 2 l B(q, w11) + l B(qbar, w20),  w20 = (2iw - J)^-1 (B(q,q) - g20 q - conj(g02) qbar),
    w11 = -J^-1 (B(q,qbar) - g11 q - conj(g11) qbar)   (solved on the stoichiometric subspace),
with l the left eigenvector of J for iw, l q = 1, and q normalised by ||q||_2 = 1 in species coordinates (so the
value is l1 / ||q||^2, which does not depend on a basis).  This is not Kuznetsov's formula (no h11, h20 and no
pairing with an adjoint of a reduced matrix).  Two conversions of the published constants:
  dec   : every published constant is the exact decimal it is written as (0.02 = 1/50, kon = 1.6e5/1e9, koff = kon*Kd)
  float : every constant is the binary double nearest to it, and kon = fl(1.6e5/1e9), koff = fl(kon*Kd)
Starting guesses for the state come from the double-precision continuation checks/design/cont.py (guesses only).
usage: python3 -I hopf_hkw.py OUT.json
"""
import sys, json
from fractions import Fraction
import mpmath as mp

mp.mp.dps = 60
SP = ['M', 'Mp', 'Mpp', 'MAPKK', 'MKP3', 'M_MAPKK', 'Mp_MAPKK', 'Mpp_MKP3', 'Mp_MKP3_dep', 'Mp_MKP3', 'M_MKP3',
      'Z', 'XZ']
ix = {s: i for i, s in enumerate(SP)}
# (constant, reactants, products), as written in the model listing; decoy on Mp_MAPKK
RX = [('0.02', 'M MAPKK', 'M_MAPKK'), ('1', 'M_MAPKK', 'M MAPKK'), ('0.01', 'M_MAPKK', 'Mp MAPKK'),
      ('0.032', 'Mp MAPKK', 'Mp_MAPKK'), ('1', 'Mp_MAPKK', 'Mp MAPKK'), ('15', 'Mp_MAPKK', 'Mpp MAPKK'),
      ('0.045', 'Mpp MKP3', 'Mpp_MKP3'), ('1', 'Mpp_MKP3', 'Mpp MKP3'), ('0.092', 'Mpp_MKP3', 'Mp_MKP3_dep'),
      ('1', 'Mp_MKP3_dep', 'Mp MKP3'), ('0.01', 'Mp MKP3', 'Mp_MKP3_dep'),
      ('0.01', 'Mp MKP3', 'Mp_MKP3'), ('1', 'Mp_MKP3', 'Mp MKP3'), ('0.5', 'Mp_MKP3', 'M_MKP3'),
      ('0.086', 'M_MKP3', 'M MKP3'), ('0.0011', 'M MKP3', 'M_MKP3'),
      ('kon', 'Mp_MAPKK Z', 'XZ'), ('koff', 'XZ', 'Mp_MAPKK Z')]
# conservation laws: ERK (every M-containing form, XZ included), MEK, MKP3, decoy
LAWS = [['M', 'Mp', 'Mpp', 'M_MAPKK', 'Mp_MAPKK', 'Mpp_MKP3', 'Mp_MKP3_dep', 'Mp_MKP3', 'M_MKP3', 'XZ'],
        ['MAPKK', 'M_MAPKK', 'Mp_MAPKK', 'XZ'], ['MKP3', 'Mpp_MKP3', 'Mp_MKP3_dep', 'Mp_MKP3', 'M_MKP3'], ['Z', 'XZ']]
TOT = [6928, 5416, 1338]


def consts(kon_M, Kd, conv):
    if conv == 'dec':
        kon = Fraction(kon_M) / 10 ** 9
        k = {'kon': kon, 'koff': kon * Fraction(Kd)}
        f = lambda s: Fraction(s)
    else:
        kd = float(kon_M) / 1e9
        k = {'kon': Fraction(kd), 'koff': Fraction(kd * float(Kd))}
        f = lambda s: Fraction(float(s))
    return [k[c] if c in k else f(c) for c, _, _ in RX]


class Model:
    def __init__(self, kon_M, Kd, conv):
        self.kq = consts(kon_M, Kd, conv)
        self.k = [mp.mpf(q.numerator) / q.denominator for q in self.kq]
        self.re = [[ix[s] for s in a.split()] for _, a, _ in RX]
        self.N = [[0] * len(RX) for _ in SP]
        for j, (_, a, b) in enumerate(RX):
            for s in a.split(): self.N[ix[s]][j] -= 1
            for s in b.split(): self.N[ix[s]][j] += 1
        self.W = [[1 if s in L else 0 for s in SP] for L in LAWS]
        for row in self.W:
            assert all(sum(row[i] * self.N[i][j] for i in range(13)) == 0 for j in range(len(RX)))

    def F(self, x):
        v = [self.k[j] * mp.fprod(x[i] for i in self.re[j]) for j in range(len(RX))]
        return [mp.fsum(self.N[i][j] * v[j] for j in range(len(RX)) if self.N[i][j]) for i in range(13)]

    def J(self, x):
        Jm = mp.zeros(13, 13)
        for j, rs in enumerate(self.re):
            for s in rs:
                d = self.k[j] * mp.fprod(x[o] for o in rs if o != s) if len(rs) == 2 else self.k[j]
                for i in range(13):
                    if self.N[i][j]: Jm[i, s] += self.N[i][j] * d
        return Jm

    def B(self, u, w):
        out = [mp.mpc(0)] * 13
        for j, rs in enumerate(self.re):
            if len(rs) == 2:
                a, b = rs
                t = self.k[j] * (u[a] * w[b] + u[b] * w[a])
                for i in range(13):
                    if self.N[i][j]: out[i] += self.N[i][j] * t
        return out

    def steady(self, x, D, it=60):
        T = TOT + [D]
        Wm = mp.matrix(self.W)
        for _ in range(it):
            f = self.F(x)
            r = [f[i] - mp.fsum(self.W[a][i] * (mp.fsum(self.W[a][c] * x[c] for c in range(13)) - T[a]) for a in range(4))
                 for i in range(13)]
            Jm = self.J(x) - Wm.T * Wm
            dx = mp.lu_solve(Jm, mp.matrix(r))
            x = [x[i] - dx[i] for i in range(13)]
            if mp.norm(dx) < mp.mpf(10) ** (-mp.mp.dps + 8) * 1e4: break
        assert all(v > 0 for v in x)
        return x

    def crit(self, x, wguess):
        ev = mp.eig(self.J(x), left=False, right=False)
        c = [e for e in ev if mp.im(e) > mp.mpf(10) ** -20]
        e = min(c, key=lambda e: abs(mp.im(e) - wguess) + abs(mp.re(e)))
        return e


def hopf(m, x0, D0, w0):
    x = m.steady(x0, mp.mpf(D0))
    Da, Db = mp.mpf(D0) - mp.mpf('1e-4'), mp.mpf(D0) + mp.mpf('1e-4')
    xa = m.steady(x, Da); xb = m.steady(x, Db)
    fa = mp.re(m.crit(xa, w0)); fb = mp.re(m.crit(xb, w0))
    for _ in range(40):
        Dc = Db - fb * (Db - Da) / (fb - fa)
        xc = m.steady(xb, Dc)
        fc = mp.re(m.crit(xc, w0))
        Da, fa, Db, fb, xb = Db, fb, Dc, fc, xc
        if abs(Db - Da) < mp.mpf(10) ** (-45): break
    return Db, xb, abs(Db - Da)


def l1_hkw(m, x):
    """Hassard-Kazarinoff-Wan: c1 = i/(2w)(g20 g11 - 2|g11|^2 - |g02|^2/3) + g21/2, l1 = Re c1 / w.
    Returns l1 for the eigenvector q normalised by ||q||_2 = 1 in species coordinates (l1 scales as ||q||^2)."""
    Jm = m.J(x)
    ev, L, R = mp.eig(Jm, left=True, right=True)
    i = max((k for k in range(13) if mp.im(ev[k]) > mp.mpf(10) ** -20), key=lambda k: -abs(mp.re(ev[k])))
    lam = ev[i]; w = mp.im(lam)
    q = [R[r, i] for r in range(13)]
    nq = mp.sqrt(mp.fsum(abs(v) ** 2 for v in q)); q = [v / nq for v in q]
    l = [L[i, c] for c in range(13)]                   # row: l J = lam l
    s = mp.fsum(l[c] * q[c] for c in range(13)); l = [v / s for v in l]
    qb = [mp.conj(v) for v in q]
    dot = lambda a, b: mp.fsum(a[c] * b[c] for c in range(13))
    lb = [mp.conj(v) for v in l]
    Bqq, Bqqb, Bqbqb = m.B(q, q), m.B(q, qb), m.B(qb, qb)
    g20, g11, g02 = dot(l, Bqq), dot(l, Bqqb), dot(l, Bqbqb)
    Wm = mp.matrix(m.W); WtW = Wm.T * Wm
    H20 = [Bqq[c] - g20 * q[c] - mp.conj(g02) * qb[c] for c in range(13)]
    H11 = [Bqqb[c] - g11 * q[c] - mp.conj(g11) * qb[c] for c in range(13)]
    # on the stoichiometric subspace S: J + W^T W (resp. 2iw - J + W^T W) is invertible and agrees with J on S
    w20 = mp.lu_solve(2j * w * mp.eye(13) - Jm + WtW, mp.matrix(H20))
    w11 = mp.lu_solve(-(Jm + WtW), mp.matrix(H11))
    w20 = [w20[c] for c in range(13)]; w11 = [w11[c] for c in range(13)]
    assert max(abs(dot(Wm.tolist()[a], w20)) + abs(dot(Wm.tolist()[a], w11)) for a in range(4)) < mp.mpf(10) ** -40
    g21 = 2 * dot(l, m.B(q, w11)) + dot(l, m.B(qb, w20))
    c1 = 1j / (2 * w) * (g20 * g11 - 2 * abs(g11) ** 2 - abs(g02) ** 2 / 3) + g21 / 2
    return mp.re(c1) / w, w, mp.re(lam), [float(abs(e)) for e in ev]


GUESS = [('onset', 1.6e5, 5.66, 9109.9125, 0.0036), ('upper', 1.6e5, 5.66, 9603.4198, 0.00544),
         ('b_onset', 1.6e4, 2.395, 6604.1659, 0.000675), ('b_restab', 1.6e4, 2.395, 7653.5621, 0.0012)]


def guesses():
    import os
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'design'))
    import numpy as np
    import cont
    import design_model as DM
    out = {}
    for nm, kon, kd, dg, w in GUESS:
        m = DM.Model(kon, kd)
        br = cont.run(kon, kd, dg * 0.98, 5.0)
        P = [p for p in br[0]['pts'] if 'ev' in p]
        y0, ok = cont.newton_y(m, np.array(P[-1]['y']), dg, tol=1e-14)
        out[nm] = dict(kon_M=kon, Kd=kd, D=dg, w=w, x=dict(zip(DM.SP, [float(v) for v in m.x(y0, dg)])))
    return out


def main():
    G = guesses()
    out = {}
    for nm, g in G.items():
        for conv in ('dec', 'float'):
            m = Model(repr(float(g['kon_M'])), repr(float(g['Kd'])), conv)
            x0 = [mp.mpf(g['x'][s]) for s in SP]
            D, x, err = hopf(m, x0, g['D'], g['w'])
            l1, w, re, _ = l1_hkw(m, x)
            out['%s/%s' % (nm, conv)] = dict(D=mp.nstr(D, 40), D_step=mp.nstr(err, 3), omega=mp.nstr(w, 25),
                                             re_lambda=mp.nstr(re, 3), l1_per_q2=mp.nstr(l1, 40))
            print(nm, conv, 'D_T', mp.nstr(D, 30), '(last step %s)' % mp.nstr(err, 3), 'l1/|q|^2 =', mp.nstr(l1, 15),
                  flush=True)
    json.dump(out, open(sys.argv[1], 'w'), indent=1)


if __name__ == '__main__':
    main()
