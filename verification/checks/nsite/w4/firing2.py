"""Exact firing decision with sympy exact real-root isolation (independent of checks/firing.py), plus a STRICT
non-firing test used by the padding lemma.
Re(u) = Re(p conj r)(i w), L(u) = Im(p conj r)(i w)/w, u = w^2 (polynomials over Q).
  fires         <=> exists u > 0 with Re(u) < 0 < L(u)              (quadrant criterion, r(i w) != 0 case)
  strict_nofire <=> L(0) = W < 0 and for every u >= 0: Re(u) > 0 or L(u) < 0
(strict non-firing excludes touching the closed second quadrant; it implies r(i w) != 0 for w > 0 and is an open
condition on the coefficients of p and r, uniformly in u, because Re is monic in u)."""
from fractions import Fraction as Fr
import sympy as S
u = S.Symbol('u')

def _parts(c):
    re, im = {}, {}
    for k, a in enumerate(c):
        j, e = k % 4, k // 2
        if j == 0: re[e] = re.get(e, 0) + a
        elif j == 2: re[e] = re.get(e, 0) - a
        elif j == 1: im[e] = im.get(e, 0) + a
        else: im[e] = im.get(e, 0) - a
    return re, im

def _poly(d):
    return S.Poly(sum((S.Rational(Fr(v).numerator, Fr(v).denominator)*u**e for e, v in d.items()), S.Integer(0)), u, domain='QQ')

def re_L(p, r):
    """p, r: coefficient lists low -> high (Fractions)."""
    pr, pi = _parts(p); rr, ri = _parts(r)
    Pre, Pim, Rre, Rim = map(_poly, (pr, pi, rr, ri))
    U = S.Poly(u, u, domain='QQ')
    return Pre*Rre + U*Pim*Rim, Pim*Rre - Pre*Rim

def _pos_intervals(P):
    """disjoint rational isolating intervals [a,b] with 0 < a <= b of the positive real roots (Sturm counts)."""
    Q = S.Poly(S.quo(P, S.gcd(P, P.diff(u))), u, domain='QQ')   # squarefree part
    out = []
    for (a, b), m in Q.intervals():
        a, b = S.Rational(a), S.Rational(b)
        if b <= 0: continue
        if a == b: out.append([a, b]); continue
        if a <= 0:                       # root in (0, b]; Q(0) != 0 is checked by the caller
            if Q.count_roots(0, b) == 0: continue   # the root was <= 0 (closed interval counts)
            c = b
            while Q.count_roots(0, c/2) > 0: c = c/2
            a = c/2                       # no root in [0, c/2], one root in (c/2, c]
            b = c
            if Q.count_roots(a, b) != 1: raise RuntimeError('isolation')
        out.append([a, b])
    return out

def _refine(P, iv):
    a, b = iv
    if a == b: return [a, b]
    Q = S.Poly(S.quo(P, S.gcd(P, P.diff(u))), u, domain='QQ')
    m = (a + b)/2
    if Q.eval(m) == 0: return [m, m]
    return [a, m] if Q.count_roots(a, m) > 0 else [m, b]

def analyse(p, r):
    Re, L = re_L(p, r)
    if Re.is_zero or L.is_zero: return dict(fires=None, strict_nofire=False, note='identically zero part')
    g = S.gcd(Re, L)
    common_pos = g.degree() > 0 and len(_pos_intervals(g)) > 0
    IR = [(iv, 'R') for iv in _pos_intervals(Re)]; IL = [(iv, 'L') for iv in _pos_intervals(L)]
    # make all intervals disjoint and with positive lower end (refine; a root at 0 itself is impossible if p0 r0 != 0, W != 0)
    for _ in range(200):
        allv = sorted(IR + IL, key=lambda t: t[0][0])
        bad = [t for t in allv if t[0][0] <= 0 and t[0][0] != t[0][1]]
        clash = [(allv[i], allv[i+1]) for i in range(len(allv)-1) if allv[i][0][1] >= allv[i+1][0][0]]
        if not bad and not clash: break
        if common_pos and clash and _ > 60: break
        for t in bad + [c for pair in clash for c in pair]:
            P = Re if t[1] == 'R' else L
            if t[0][0] == t[0][1]: continue
            t[0][:] = _refine(P, t[0])
        IR = [t for t in IR if t[0][1] > 0]; IL = [t for t in IL if t[0][1] > 0]
    else:
        raise RuntimeError('could not separate roots')
    allv = sorted(IR + IL, key=lambda t: t[0][0])
    sep = all(allv[i][0][1] < allv[i+1][0][0] for i in range(len(allv)-1)) and all(t[0][0] > 0 for t in allv)
    pts = [S.Rational(0)]
    if allv: pts.append(allv[0][0][0]/2)
    for i in range(len(allv)-1): pts.append((allv[i][0][1] + allv[i+1][0][0])/2)
    pts.append((allv[-1][0][1] + 1)*2 if allv else S.Rational(1))
    fires = any(t > 0 and Re.eval(t) < 0 < L.eval(t) for t in pts)
    W = L.eval(0)
    strict = (not common_pos) and sep and W < 0 and all(Re.eval(t) > 0 or L.eval(t) < 0 for t in pts)
    if strict:   # at each root of one polynomial the other has the sign required (constant on the isolating interval)
        for iv, w in allv:
            if w == 'R':
                if not (L.eval(iv[0]) < 0 and L.eval(iv[1]) < 0): strict = False
            else:
                if not (Re.eval(iv[0]) > 0 and Re.eval(iv[1]) > 0): strict = False
    return dict(fires=fires, strict_nofire=strict, W=W, nroots_Re=len(IR), nroots_L=len(IL), common_positive_root=common_pos)
