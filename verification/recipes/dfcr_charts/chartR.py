# Region charts for DFC_R in binding-flux variables, then expansion to c0..c5 where needed.
# The region R0 has the same h-part for DFC_R as for DFC (r6 and -D6 of DFC_R are
# positive c-factors times DFC's brackets), so the DFC charts (regchart.py, cases A and B) apply unchanged in h.
# The chart acts only on h, the expansion b1 = c0+c2, b2 = c1+c3, b3 = c1+c4, b4 = c0+c5 only on c, so they commute.
# A piece (coefficient of sig^i v^j of the image, a polynomial in c, b and the remaining h and fresh variables) with
# no negative coefficient needs nothing more (b > 0); a piece with a negative coefficient is expanded in c0..c5, and
# must then have no negative coefficient. Same maps and steps as chart2.py, in this larger ring.
import os, sys
from math import factorial
import flint
CV = ['c0', 'c1', 'b1', 'b2', 'b3', 'b4', 'c2', 'c3', 'c4', 'c5']
HV = ['hM', 'hMp', 'hMpp', 'hE', 'hF', 'hME', 'hMpE', 'hMppF', 'hMpF']
NEW = CV + HV + ['s', 'u', 'v', 'sig']
cx = flint.fmpz_mpoly_ctx.get(tuple(NEW), 'lex'); G = dict(zip(NEW, cx.gens())); GENS = list(cx.gens())
ONE = cx.from_dict({tuple([0] * len(NEW)): 1}); ZERO = cx.from_dict({})
P, Q, e, f, m, q, y, z = [G[n] for n in ['hMp', 'hMpp', 'hE', 'hF', 'hME', 'hMpE', 'hMppF', 'hMpF']]
s, u, v, t = G['s'], G['u'], G['v'], G['sig']
g1 = P*Q*(e*z+f*z-m*y-m*z-y*z) + P*(e*f*z+e*y*z-2*f*m*y-f*m*z-m*y*z) + Q*(e*f*z-f*m*y-m*y*z)
g0 = P*Q*(e*z+f*z+z*z) + P*e*f*z + Q*(e*f*z+e*z*z)
kap = P*Q*z + P*(f*z+y*z) + Q*f*z; nu = e*kap - g1
EXP = list(GENS)
for bn, cs in (('b1', ('c0', 'c2')), ('b2', ('c1', 'c3')), ('b3', ('c1', 'c4')), ('b4', ('c0', 'c5'))):
    EXP[NEW.index(bn)] = G[cs[0]] + G[cs[1]]
KEYN = ['c0', 'c1', 'b1', 'b2', 'b3', 'b4', 'hMp', 'hMpp', 'hE', 'hF', 'hME', 'hMpE', 'hMppF', 'hMpF']   # input keys (build_R.py)
def lift(d):
    idx = [NEW.index(n) for n in KEYN]; out = {}
    for k, c in d.items():
        ee = [0] * len(NEW)
        for i, x in zip(idx, k): ee[i] = x
        out[tuple(ee)] = c
    return cx.from_dict(out)
LAST = {}
LOWMEM = os.environ.get('CHART_LOWMEM') == '1'   # last step one v-piece at a time (same pieces, less memory)
LOWMEM2 = os.environ.get('CHART_LOWMEM2') == '1'  # also the s-step one sig-piece at a time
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
    gg = list(GENS); gg[NEW.index(var)] = val; return p.compose(*gg)
def horner(Cs, Nn, Dd):
    d = len(Cs) - 1; acc = Cs[d]; DP = [ONE]
    for k in range(d - 1, -1, -1):
        DP.append(DP[-1] * Dd); acc = acc * Nn
        if not Cs[k].is_zero(): acc = acc + Cs[k] * DP[-1]
    return acc
def expand(V): return V.compose(*EXP)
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
    p1 = horner(C1, qnum, z); del C1
    Cs = coefs(p1, 's'); LAST['d2'] = len(Cs) - 1; del p1
    if LOWMEM2:   # s-step one sig-piece at a time (as chart2.py with CHART_LOWMEM2): same pieces, less memory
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
        NPI = d2 + 1; PI = None
    else:
        PI = coefs(horner(Cs, sN, sD), 'sig'); del Cs
        d3 = max(deg(qq, 'hE') for qq in PI); LAST['d3'] = d3; NPI = len(PI)
    for i in range(NPI):
        if PI is None: qq = PIi(i) if i not in skip else ZERO
        else: qq = PI[i]; PI[i] = None
        if i in skip or qq.is_zero(): i_done(i); continue
        Qk = coefs(qq, 'hE'); Qk += [ZERO] * (d3 + 1 - len(Qk)); del qq
        if LOWMEM:   # one v-piece at a time: V_j = sum_k C(k,j) Q_k KA^(d3-k) NU^(k-j), Horner in NU = eN - v
            nuv = eN - v; DP = [ONE]
            for k in range(d3): DP.append(DP[-1] * eD)
            QK = [Qk[k] * DP[d3 - k] if not Qk[k].is_zero() else ZERO for k in range(d3 + 1)]; del Qk, DP
            for j in range(d3 + 1):
                V = ZERO
                for k in range(d3, j - 1, -1):
                    V = V * nuv
                    if not QK[k].is_zero(): V = V + comb(k, j) * QK[k]
                if not V.is_zero(): report((i, j), V)
                del V
            del QK; i_done(i); continue
        VL = coefs(horner(Qk, eN, eD), 'v'); del Qk      # hE -> eN / eD, split by v-degree
        for j, V in enumerate(VL):
            if not V.is_zero(): report((i, j), V)
        del VL; i_done(i)
