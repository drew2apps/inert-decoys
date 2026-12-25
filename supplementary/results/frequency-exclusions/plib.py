"""earlier study `frequency-exclusions`: shared exact/numeric setup.
Convex coordinates as in earlier study `stable-core-firing` (clib): h = 1/x (9 species), cycle weights c, and u = w^2.
P = R + h_X D (reduced core polynomial, degree m = 6). b_k, d_k coefficients of R, D (lists a0..a6, b0 = 1, d0 = 0).
Line types (other variables fixed, h_X > 0 varies):
 A: d6 > 0, or d6 = 0 < b6 stable states unbounded above in h_X -> need zeta = D/R never in open Q2
 C: b6 < 0 < d6 (part of A in the sense above: stable for h_X > t_f)
 B: b6 > 0 > d6 stable h_X < t_f -> need the fold state not to fire:
 Psi = At/R in open Q1 forbidden, At(l) = sum_{k<=5} A_k l^(5-k), A_k = b6 d_k - b_k d6 (A_0 = -d6 > 0)
Normalised forms at l = i w (polynomials in u):
 zeta in open Q2 <=> K1 > 0 and G1 < 0, G1 = Re(D conj R), K1 = Im(D conj R)/w
 Psi in open Q1 <=> F1 > 0 and F2 > 0, F1 = Re(At conj R), F2 = Im(At conj R)/w
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'stable-core-firing'))
sys.path.insert(0, os.path.join(HERE, '..', 'decoy-criterion'))
import clib
import numpy as np


def bd(net, X):
    S = clib.setup(net); a = clib.reduce(clib.coeffs(S)); m = len(a) - 1
    i = S['sp'].index(X)
    b, d = [], []
    for x in a:
        dd = x.derivative(i); b.append(x - S['H'][i] * dd); d.append(dd)
    return S, a, b, d, m, i


def eo(co, U, m):
    """co = [c0..cm] for sum c_k l^(m-k); return (Pe, Po) with P(iw) = Pe(u) + i w Po(u)."""
    Pe = 0 * U; Po = 0 * U
    for k, c in enumerate(co):
        e = m - k
        if e % 2 == 0:
            Pe = Pe + c * U ** (e // 2) * (-1) ** (e // 2)
        else:
            Po = Po + c * U ** ((e - 1) // 2) * (-1) ** ((e - 1) // 2)
    return Pe, Po


def polys(net, X):
    S, a, b, d, m, i = bd(net, X); U = S['U']; z = 0 * U
    Re, Ro = eo(b, U, m)
    De, Do = eo([z] + d[1:], U, m)
    G1 = Re * De + U * Ro * Do; K1 = Do * Re - De * Ro
    A = [b[m] * d[k] - b[k] * d[m] for k in range(m)]          # A_0..A_{m-1}; A_0 = -d6 (b0 = 1, d0 = 0)
    Ae, Ao = eo(A, U, m - 1)
    F1 = Ae * Re + U * Ao * Ro; F2 = Ao * Re - Ae * Ro
    return dict(S=S, a=a, b=b, d=d, m=m, i=i, Re=Re, Ro=Ro, De=De, Do=Do, G1=G1, K1=K1, A=A, F1=F1, F2=F2)


class Num:
    """fast float evaluation of the coefficient lists on many states."""
    def __init__(self, net, X):
        S, a, b, d, m, i = bd(net, X)
        self.S, self.m, self.i = S, m, i
        self.nv = S['ctx'].nvars(); self.names = S['hn'] + S['cn']
        def comp(f):
            if f == 0: return np.zeros((0, self.nv)), np.zeros(0)
            return np.array(f.monoms(), float).reshape(-1, self.nv), np.array([int(c) for c in f.coeffs()], float)
        self.b = [comp(x) for x in b]; self.d = [comp(x) for x in d]

    def ev(self, lg, polyc):
        E, C = polyc
        if len(C) == 0: return np.zeros(lg.shape[0])
        # scale to avoid overflow: evaluate in log space with max-shift per row
        t = lg @ E.T; mx = t.max(1, keepdims=True)
        return (np.exp(t - mx) * C).sum(1) * np.exp(mx[:, 0])

    def coeffs(self, lg):
        return np.array([self.ev(lg, x) for x in self.b]).T, np.array([self.ev(lg, x) for x in self.d]).T
