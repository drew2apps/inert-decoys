# Second implementation of the two region charts (package copy; used by checks/fb_charts.py --impl2) (same maps as regchart.caseA / caseB), organised differently:
#  - the last, polynomial substitution (case A: hMppF -> f + u; case B: hF -> y + u) is applied FIRST, to the input
#    and to the chart's own polynomials (it commutes with the later ring operations);
#  - each rational step sum_k C_k N^k D^(d-k) is formed by a Horner recursion (d multiplications), and its pieces are
#    read off by the degree of the fresh variable (sig, then v).
# Pieces are the coefficients of sig^i v^j of the image; the image has no negative coefficient iff no piece has one.
import sys, os
from math import factorial
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from lib.regchart import cx, NEW, G, ONE, g0, g1, kap, nu, P, Q, e, f, m, y, z, s, u, v, t
ZERO = cx.from_dict({}); GENS = list(cx.gens()); LAST = {}
LOWMEM = os.environ.get('CHART_LOWMEM') == '1'
LOWMEM2 = os.environ.get('CHART_LOWMEM2') == '1'   # also the s-step one sig-piece at a time   # last step one v-piece at a time (same pieces, less memory)
from math import comb
def deg(p, var): return p.degrees()[NEW.index(var)] if not p.is_zero() else -1
def nneg(p): return sum(1 for c in p.coeffs() if c < 0)
def coefs(p, var):
    d = deg(p, var); out = []; dp = p
    for k in range(d + 1):
        out.append(dp.subs({var: 0}) // factorial(k) if k else dp.subs({var: 0}))
        if k < d: dp = dp.derivative(var)
    return out
def sub(p, var, val):
    g = list(GENS); g[NEW.index(var)] = val; return p.compose(*g)
def horner(Cs, Nn, Dd):
    """sum_k Cs[k] * Nn^k * Dd^(d-k), d = len(Cs) - 1"""
    d = len(Cs) - 1; acc = Cs[d]; DP = [ONE]
    for k in range(d - 1, -1, -1):
        DP.append(DP[-1] * Dd); acc = acc * Nn
        if not Cs[k].is_zero(): acc = acc + Cs[k] * DP[-1]
    return acc
def blocks(p, case, report, skip=frozenset(), i_done=lambda i: None):
    if case == 'A':
        Y = f + u; p = sub(p, 'hMppF', Y)
        G0, G1, KA, NU = (sub(x, 'hMppF', Y) for x in (g0, g1, kap, nu))
        qnum = m * Y * s; sN, sD = G0 + t, G1; eN, eD = NU + v, KA
    else:
        F = y + u; p = sub(p, 'hF', F)
        G0, G1 = sub(g0, 'hF', F), sub(g1, 'hF', F)
        qnum = m * y * s; sN = G0 * (e + m) * u + G1 * (e * F + 2 * e * z) * t; sD = G1 * (e + m) * u * (1 + t)
        eN, eD = m * (u + y + z) + v, z
    C1 = coefs(p, 'hMpE'); LAST['d1'] = len(C1) - 1
    p1 = horner(C1, qnum, z); del C1                     # hMpE -> m*y*s / z
    Cs = coefs(p1, 's'); LAST['d2'] = len(Cs) - 1; del p1
    if LOWMEM2:   # s-step one sig-piece at a time (two passes: degrees, then pieces); same pieces as below
        d2 = len(Cs) - 1; DP = [ONE]
        Dbase = G1 if case == 'A' else G1 * (e + m) * u                 # sD without the factor (1 + t)
        for k in range(d2): DP.append(DP[-1] * Dbase)
        CK = [Cs[k] * DP[d2 - k] if not Cs[k].is_zero() else ZERO for k in range(d2 + 1)]; del Cs, DP
        if case == 'A':
            def PIi(i):    # sum_k C(k,i) CK_k G0^(k-i)   (sN = G0 + t, sD = G1)
                acc = ZERO
                for k in range(d2, i - 1, -1):
                    acc = acc * G0
                    if not CK[k].is_zero(): acc = acc + comb(k, i) * CK[k]
                return acc
        else:
            Aq = G0 * (e + m) * u; Bq = G1 * (e * F + 2 * e * z); PA = [ONE]; PB = [ONE]
            for k in range(d2): PA.append(PA[-1] * Aq); PB.append(PB[-1] * Bq)
            def PIi(i):    # [t^i] sum_k CK_k (Aq + Bq t)^k (1 + t)^(d2-k)
                acc = ZERO
                for k in range(d2 + 1):
                    if CK[k].is_zero(): continue
                    inner = ZERO
                    for a_ in range(max(0, i - (d2 - k)), min(k, i) + 1):
                        inner = inner + comb(k, a_) * comb(d2 - k, i - a_) * PA[k - a_] * PB[a_]
                    if not inner.is_zero(): acc = acc + CK[k] * inner
                return acc
        d3 = max(deg(PIi(i), 'hE') for i in range(d2 + 1)); LAST['d3'] = d3
        PI = None
    else:
        PI = coefs(horner(Cs, sN, sD), 'sig'); del Cs       # s -> sN / sD, split by sig-degree
        d3 = max(deg(q, 'hE') for q in PI); LAST['d3'] = d3
    for i in range(LAST['d2'] + 1):
        if PI is None:
            q = PIi(i) if i not in skip else ZERO
        else:
            if i >= len(PI): break
            q = PI[i]; PI[i] = None
        if i in skip or q.is_zero(): i_done(i); continue
        Qk = coefs(q, 'hE'); Qk += [ZERO] * (d3 + 1 - len(Qk)); del q
        if LOWMEM:   # one v-piece at a time: V_j = sum_k C(k,j) Q_k KA^(d3-k) NU^(k-j), Horner in NU = eN - v
            nuv = eN - v; DP = [ONE]
            for k in range(d3): DP.append(DP[-1] * eD)
            QK = [Qk[k] * DP[d3 - k] if not Qk[k].is_zero() else ZERO for k in range(d3 + 1)]; del Qk, DP
            for j in range(d3 + 1):
                V = ZERO
                for k in range(d3, j - 1, -1):
                    V = V * nuv
                    if not QK[k].is_zero(): V = V + comb(k, j) * QK[k]
                if not V.is_zero(): report((i, j), len(V), nneg(V), V)
                del V
            del QK; i_done(i); continue
        VL = coefs(horner(Qk, eN, eD), 'v'); del Qk      # hE -> eN / eD, split by v-degree
        for j, V in enumerate(VL):
            if not V.is_zero(): report((i, j), len(V), nneg(V), V)
        del VL; i_done(i)
