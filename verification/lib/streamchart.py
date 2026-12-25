# Streamed region charts (same maps as regchart.caseA/caseB), split exactly by the degrees of the fresh chart
# variables: case A by (sig, v, u), case B by (sig, v). Each piece is the coefficient of sig^i v^j [u^l] of the
# chart image, so the image has no negative coefficient iff no piece has one, and n_out = sum of piece sizes.
# Coefficients in one variable are taken with C-level derivative + subs (no Python term dicts).
import sys, os
from math import comb, factorial
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from lib.regchart import cx, NEW, G, ONE, g0, g1, kap, nu, P, Q, e, f, m, q, y, z, s, u, v, t

ZERO = cx.from_dict({})
KEEP = int(float(os.environ.get('KEEP_TERMS', '5e6')))
FASTB = os.environ.get('CHART_FASTB') == '1'   # case B with tcoefs (same pieces, fewer multiplications)   # keep step-2 blocks (up to this many terms in all) instead of recomputing them
def deg(p, var): return p.degrees()[NEW.index(var)] if not p.is_zero() else -1
def coefs(p, var):
    """list c_k with p = sum c_k var^k (c_k free of var)."""
    d = deg(p, var); out = []; dp = p
    for k in range(d + 1):
        out.append(dp.subs({var: 0}) // factorial(k) if k else dp.subs({var: 0}))
        if k < d: dp = dp.derivative(var)
    return out
class Pw:
    def __init__(self, b): self.b = b; self.c = [ONE]
    def __getitem__(self, n):
        while len(self.c) <= n: self.c.append(self.c[-1] * self.b)
        return self.c[n]
def nneg(p): return sum(1 for c in p.coeffs() if c < 0)
def tcoefs_rev(Q, W, Z):
    """v-coefficients of sum_k Q_k W^k Z^(d-k), W = N + v: Horner acc = acc*W + Q_k*Z^(d-k) from the top."""
    d = len(Q) - 1; ZP = Pw(Z); acc = Q[d]
    for k in range(d - 1, -1, -1):
        acc = acc * W
        if not Q[k].is_zero(): acc = acc + Q[k] * ZP[d - k]
    return coefs(acc, 'v')
def tcoefs(C, N, Dn, var):
    """var-coefficients of sum_k C_k N^k Dn^(d-k), d = len(C) - 1, with N, Dn containing var:
    acc_j = acc_(j-1)*Dn + C_j*N^j (d multiplications by Dn instead of d^2 products), then split by var-degree."""
    NP = Pw(N); acc = C[0]
    for j in range(1, len(C)):
        acc = acc * Dn
        if not C[j].is_zero(): acc = acc + C[j] * NP[j]
    return coefs(acc, var)

LAST = {}   # denominator degrees of the last chart (hMpE, s, hE), for the point check in run_phi2.py
def step1(p):  # hMpE -> m*y*s / z
    C = coefs(p, 'hMpE'); d = len(C) - 1; LAST['d1'] = d; N = Pw(m * y * s); D = Pw(z)
    out = ZERO
    for k, c in enumerate(C):
        if not c.is_zero(): out += c * N[k] * D[d - k]
    return out

def pieces_A(p, report, skip=frozenset(), ij_done=lambda i, j: None):
    p1 = step1(p); C = coefs(p1, 's'); d2 = len(C) - 1
    G0, G1 = Pw(g0), Pw(g1)
    def Pi(i):
        acc = ZERO
        for k in range(i, d2 + 1):
            if not C[k].is_zero(): acc += comb(k, i) * C[k] * G0[k - i] * G1[d2 - k]
        return acc
    PIC = {}; d3 = -1
    for i in range(d2 + 1):
        pi = Pi(i); d3 = max(d3, deg(pi, 'hE'))
        if sum(map(len, PIC.values())) + len(pi) <= KEEP: PIC[i] = pi
        del pi
    LAST['d2'] = d2; LAST['d3'] = d3
    NU, KA = Pw(nu), Pw(kap)
    for i in range(d2 + 1):
        Qk = coefs(PIC.pop(i) if i in PIC else Pi(i), 'hE'); Qk += [ZERO] * (d3 + 1 - len(Qk))
        for j in range(d3 + 1):
            if (i, j) in skip: continue
            V = ZERO
            for k in range(j, d3 + 1):
                if not Qk[k].is_zero(): V += comb(k, j) * Qk[k] * NU[k - j] * KA[d3 - k]
            if V.is_zero(): ij_done(i, j); continue
            W = coefs(V, 'hMppF'); F = Pw(f)
            for l in range(len(W)):
                U = ZERO
                for k in range(l, len(W)):
                    if not W[k].is_zero(): U += comb(k, l) * W[k] * F[k - l]
                if not U.is_zero(): report((i, j, l), len(U), nneg(U), U)
            del V, W; ij_done(i, j)

def pieces_B(p, report, skip=frozenset(), ij_done=lambda i, j: None):
    p1 = step1(p); C = coefs(p1, 's'); d2 = len(C) - 1
    A = g0 * (e + m) * u; B = g1 * (e * f + 2 * e * z); Cd = g1 * (e + m) * u
    PA, PB, PC = Pw(A), Pw(B), Pw(Cd)
    def Pi(i):  # coeff of t^i in sum_k C_k (A+Bt)^k (Cd(1+t))^(d2-k)
        acc = ZERO
        for k in range(d2 + 1):
            if C[k].is_zero(): continue
            inner = ZERO
            for a in range(max(0, i - (d2 - k)), min(k, i) + 1):
                inner += comb(k, a) * comb(d2 - k, i - a) * PA[k - a] * PB[a]
            if not inner.is_zero(): acc += C[k] * PC[d2 - k] * inner
        return acc
    if FASTB:
        PIL = tcoefs(C, A + B * t, Cd * (1 + t), 'sig'); PIL += [ZERO] * (d2 + 1 - len(PIL))
        PIC = dict(enumerate(PIL)); del PIL; d3 = max(deg(q, 'hE') for q in PIC.values())
    else:
        PIC = {}; d3 = -1
        for i in range(d2 + 1):
            pi = Pi(i); d3 = max(d3, deg(pi, 'hE'))
            if sum(map(len, PIC.values())) + len(pi) <= KEEP: PIC[i] = pi
            del pi
    LAST['d2'] = d2; LAST['d3'] = d3
    N = m * (u + y + z); PN, PZ = Pw(N), Pw(z)
    for i in range(d2 + 1):
        Qk = coefs(PIC.pop(i) if i in PIC else Pi(i), 'hE'); Qk += [ZERO] * (d3 + 1 - len(Qk))
        if FASTB:     # v-coefficients of sum_k Q_k (N + v)^k z^(d3-k), all at once
            VL = tcoefs_rev(Qk, N + v, z)
            VL += [ZERO] * (d3 + 1 - len(VL))
        for j in range(d3 + 1):
            if (i, j) in skip: continue
            if FASTB:
                V = VL[j]
            else:
                V = ZERO
                for k in range(j, d3 + 1):
                    if not Qk[k].is_zero(): V += comb(k, j) * Qk[k] * PN[k - j] * PZ[d3 - k]
            if V.is_zero(): ij_done(i, j); continue
            W = coefs(V, 'hF'); YU = Pw(y + u); out = ZERO
            for k, w in enumerate(W):
                if not w.is_zero(): out += w * YU[k]
            report((i, j), len(out), nneg(out), out)
            del V, W, out; ij_done(i, j)
