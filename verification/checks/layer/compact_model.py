"""Model of the DFC layer segment identity, written from the reaction network (second, independent implementation).
Coordinates (centred, affine in totals): M=sS(x0+c), Mp=sS(x1+c), E=sE(x2+c), F=sF(x3+c), ME=sE(x4+c), MppF=sF(x5+c),
MpE=E_T-E-ME, MpF=F_T-F-MppF, Mpp=S_T-M-Mp-ME-MpE-MppF-MpF, totals theta(t)=theta_a+t(theta_b-theta_a), t in [0,1].
Field: f_i = (d species_i/dt)/(component scale)/gs,  fb_i = f_i/cs_i.
Identity:  -grad_x V . f - eta|fb|^2 = sum_blocks mult * basis^T G basis."""
import flint, itertools
from fractions import Fraction as Fr
def q(v): v = Fr(v); return flint.fmpq(v.numerator, v.denominator)
NAMES = ['x0','x1','x2','x3','x4','x5','t']
CTX = flint.fmpq_mpoly_ctx.get(NAMES, 'degrevlex')
def monos(lo, hi, n):
    out = []
    for tot in range(lo, hi + 1):
        for cmb in itertools.combinations_with_replacement(range(n), tot):
            e = [0] * n
            for i in cmb: e[i] += 1
            out.append(tuple(e))
    return out
def build(C):
    """C: dict with params, theta_a, theta_b, scales, gscale, cscale, centre, D, dtau. Returns f, fb, g (9 facets), blocks, Vmon."""
    X = CTX.gens(); one = CTX.from_dict({(0,)*7: 1}); t = X[6]; p = {k: one*q(v) for k, v in C['params'].items()}
    if C.get('rate_seg'):                       # one rate constant varies affinely in t (totals then fixed): name = a + t (b - a)
        rs = C['rate_seg']; assert C['theta_a'] == C['theta_b']; ra, rb = Fr(rs['a']), Fr(rs['b']); assert Fr(C['params'][rs['name']]) == ra
        p[rs['name']] = one*q(ra) + t*q(rb - ra)
    ta = [Fr(v) for v in C['theta_a']]; tb = [Fr(v) for v in C['theta_b']]
    ST, ET, FT = [one*q(ta[i]) + t*q(tb[i]-ta[i]) for i in range(3)]
    sS, sE, sF = [Fr(v) for v in C['scales']]; c = q(C['centre'])
    M = (X[0]+c)*q(sS); Mp = (X[1]+c)*q(sS); E = (X[2]+c)*q(sE); F = (X[3]+c)*q(sF); ME = (X[4]+c)*q(sE); MppF = (X[5]+c)*q(sF)
    MpE = ET - E - ME; MpF = FT - F - MppF; Mpp = ST - M - Mp - ME - MpE - MppF - MpF
    v1 = p['a1']*M*E - p['b1']*ME; w1 = p['k1']*ME            # M+E <-> ME -> Mp+E
    v2 = p['a2']*Mp*E - p['b2']*MpE; w2 = p['k2']*MpE          # Mp+E <-> MpE -> Mpp+E
    v3 = p['a3']*Mpp*F - p['b3']*MppF; w3 = p['l2']*MppF       # Mpp+F <-> MppF -> Mp+F
    v4 = p['a4']*Mp*F - p['b4']*MpF; w4 = p['l1']*MpF          # Mp+F <-> MpF -> M+F
    d = dict(M=-v1 + w4, Mp=w1 - v2 + w3 - v4, E=-v1 + w1 - v2 + w2, F=-v3 + w3 - v4 + w4, ME=v1 - w1, MppF=v3 - w3)
    # consistency: eliminated species' rates equal the derivative of their expressions
    dMpE = v2 - w2; dMpF = v4 - w4; dMpp = w2 - v3
    assert -d['E'] - d['ME'] == dMpE and -d['F'] - d['MppF'] == dMpF
    assert -(d['M'] + d['Mp'] + d['ME'] + dMpE + d['MppF'] + dMpF) == dMpp
    gs = q(C['gscale']); cs = [q(v) for v in C['cscale']]; comp = [sS, sS, sE, sF, sE, sF]
    f = [d[k]*q(Fr(1)/comp[i])*(1/gs) for i, k in enumerate(['M','Mp','E','F','ME','MppF'])]
    fb = [f[i]*(1/cs[i]) for i in range(6)]
    g = [M*q(1/sS), Mp*q(1/sS), E*q(1/sE), F*q(1/sF), ME*q(1/sE), MppF*q(1/sF), MpE*q(1/sE), MpF*q(1/sF), Mpp*q(1/sS)]
    w = list(fb) + [X[j]*fb[i] for i in range(6) for j in range(6)]
    blocks = []
    for B in ((one-t)*(one-t), 2*t*(one-t), t*t): blocks.append((w, B))
    for gi in g:
        for b in (one-t, t): blocks.append((fb, b*gi))
    for i in range(9):
        for k in range(i, 9): blocks.append((fb, g[i]*g[k]))
    Vmon = [m + (k,) for k in range(C['dtau']+1) for m in monos(1, C['D'], 6)]
    return dict(f=f, fb=fb, g=g, blocks=blocks, Vmon=Vmon, one=one, X=X)
