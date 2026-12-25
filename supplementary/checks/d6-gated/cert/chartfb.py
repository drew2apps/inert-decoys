# Chart fallback for one T-chart slice P (variables hMp,hE,hF,hME,hMpE,hMppF,hMpF,tau): positivity on the P1b piece
# {tau > 0, e < 0, D6 > 0} via  hMppF = K2/(hMp tau (1+rho)),  hME = (z - c0)/c1  (charts.py), denominators cleared
# with the slice's own degrees (dF in hMppF, dE in hME); multiplier exponents EXP=5 reproduce chart_sliced.py.
# (P2 = {tau > 0, e >= 0} is covered by the separate P2 chart run, which is complete for DFC_R.)
import os, flint, sympy as sp
HV = ['hMp', 'hE', 'hF', 'hME', 'hMpE', 'hMppF', 'hMpF', 'tau']
RV = ['hMp', 'hE', 'hF', 'hMpE', 'hMpF', 'tau', 'rho', 'z']
cR = flint.fmpz_mpoly_ctx.get(RV, 'lex'); G = dict(zip(RV, cR.gens()))
def setup(gdict):
    # gdict: D6c in HV (dict exponent -> coeff)
    cH = flint.fmpz_mpoly_ctx.get(HV, 'lex'); gp = cH.from_dict(gdict)
    iE, iF = HV.index('hME'), HV.index('hMppF')
    c1 = gp.derivative('hME'); c0 = gp - cH.gens()[iE] * c1
    hMp, hE, hF, tau, rho, z = G['hMp'], G['hE'], G['hF'], G['tau'], G['rho'], G['z']
    K2 = hE * hF * hMp + hE * hF * (hE + tau) + hE * hMp * (hE + tau) + hF * hMp * (hE + tau)
    n1, d1 = K2, hMp * tau * (1 + rho)
    def toR(p, F_img, W):   # p linear in hMppF, free of hME: p = a + b hMppF -> a*d1 + b*n1 (as R poly)
        assert p.degrees()[iE] == 0 and p.degrees()[iF] <= 1
        out = cR.from_dict({})
        imgs = {'hMp': G['hMp'], 'hE': G['hE'], 'hF': G['hF'], 'hMpE': G['hMpE'], 'hMpF': G['hMpF'], 'tau': G['tau']}
        for m, c in zip(p.monoms(), p.coeffs()):
            t = cR.from_dict({tuple([0] * len(RV)): int(c)})
            for v, e in zip(HV, m):
                if e and v in imgs: t *= imgs[v] ** int(e)
            t *= F_img if m[iF] == 1 else W
            out += t
        return out
    N0 = toR(c0, n1, d1); N1 = toR(c1, n1, d1)
    assert all(c < 0 for c in N0.coeffs()), 'c0 < 0 on P1b fails'
    assert all(c > 0 for c in N1.coeffs()), 'c1 > 0 fails'
    return dict(n1=n1, d1=d1, Y=z * d1 - N0, W2=N1)
def image(P, S, EXP=None):
    iE, iF = HV.index('hME'), HV.index('hMppF')
    dF = max(m[iF] for m in P); dE = max(m[iE] for m in P)
    if EXP: dF = dE = EXP
    # homogenised slice in ring (hMp,hE,hF,hMpE,hMpF,tau, X, W1, Y, W2)
    HH = ['hMp', 'hE', 'hF', 'hMpE', 'hMpF', 'tau', 'X', 'W1', 'Y', 'W2']; cHH = flint.fmpz_mpoly_ctx.get(HH, 'lex')
    keep = [HV.index(v) for v in HH[:6]]
    Ph = cHH.from_dict({tuple([int(m[i]) for i in keep] + [int(m[iF]), dF - int(m[iF]), int(m[iE]), dE - int(m[iE])]): int(c) for m, c in P.items()})
    imgs = [G[v] for v in HH[:6]] + [S['n1'], S['d1'], S['Y'], S['W2']]
    return Ph.compose(*imgs, ctx=cR)
# ---- chart S (P1a piece {hE >= hMpp, D6 > 0}; here e < 0 automatically): hME = (z - c0)/c1, cleared with c1^dE
HVS = ['hMp', 'hMpp', 'hF', 'hME', 'hMpE', 'hMppF', 'hMpF', 'sig']
RVS = ['hMp', 'hMpp', 'hF', 'hMpE', 'hMppF', 'hMpF', 'sig', 'z']
cRS = flint.fmpz_mpoly_ctx.get(RVS, 'lex'); GS = dict(zip(RVS, cRS.gens()))
def setup_S(gdict):
    iE = HVS.index('hME'); c1 = {}; c0 = {}
    for m, c in gdict.items():
        mm = [int(x) for x in m]; j = mm.pop(iE); key = tuple(mm[:7]) + (0,)   # drop hME, append z exponent 0
        (c1 if j == 1 else c0)[key] = c
    C1 = cRS.from_dict(c1); C0 = cRS.from_dict(c0)
    assert all(c < 0 for c in C0.coeffs()) and all(c > 0 for c in C1.coeffs()), 'P1a signs'
    return dict(Y=GS['z'] - C0, W=C1)
def image_S(P, S):
    iE = HVS.index('hME'); dE = max(m[iE] for m in P)
    HH = ['hMp', 'hMpp', 'hF', 'hMpE', 'hMppF', 'hMpF', 'sig', 'Y', 'W']; cHH = flint.fmpz_mpoly_ctx.get(HH, 'lex')
    keep = [HVS.index(v) for v in HH[:7]]
    Ph = cHH.from_dict({tuple([int(m[i]) for i in keep] + [int(m[iE]), dE - int(m[iE])]): int(c) for m, c in P.items()})
    return Ph.compose(*[GS[v] for v in HH[:7]], S['Y'], S['W'], ctx=cRS)
