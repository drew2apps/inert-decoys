"""Region charts of R0 = {E = -D6 > 0, r6 > 0} for DFC (decoy on M, fold eliminated), in the h-variables.
Case A: hMppF >= hF.  Case B: hMppF < hF.  Fresh chart variables s, u, v, sig range over (0, inf); denominators are
polynomials with positive coefficients.  (Same maps as in the paper's appendix; bijectivity is argued in the text.)
  A: hMpE = hME hMppF s / hMpF;  s = (g0 + sig)/g1;  hE = (nu + v)/kap;  hMppF = hF + u.
  B: hMpE = hME hMppF s / hMpF;  s = (g0 (hE+hME) u + g1 (hE hF + 2 hE hMpF) sig) / (g1 (hE+hME) u (1+sig));
     hE = (hME (u + hMppF + hMpF) + v)/hMpF;  hF = hMppF + u.
"""
import flint
NAMES = ['c0', 'c1', 'hMp', 'hMpp', 'hE', 'hF', 'hME', 'hMpE', 'hMppF', 'hMpF']
NEW = NAMES + ['s', 'u', 'v', 'sig']
cx = flint.fmpz_mpoly_ctx.get(tuple(NEW), 'lex')
G = dict(zip(NEW, cx.gens()))
ONE = cx.from_dict({tuple([0] * len(NEW)): 1})
ZERO = cx.from_dict({})


def lift(p):
    """flint polynomial in NAMES (any context with those names in that order) -> cx."""
    return cx.from_dict({tuple(int(x) for x in e) + (0, 0, 0, 0): int(c) for e, c in p.to_dict().items()})


def coefs(p, var):
    """list c_k with p = sum_k c_k var^k (c_k free of var), by C-level derivative and substitution."""
    if p.is_zero():
        return [ZERO]
    d = int(p.degrees()[NEW.index(var)])
    out, dp, fact = [], p, 1
    for k in range(d + 1):
        if k:
            fact *= k
        out.append(dp.subs({var: 0}) // fact if k else dp.subs({var: 0}))
        if k < d:
            dp = dp.derivative(var)
    return out


def subst(p, var, num, den):
    """den^d * p(var = num/den), d = degree of p in var; Horner-type accumulation (low memory)."""
    C = coefs(p, var)
    d = len(C) - 1
    acc = C[d]
    dp = ONE
    for k in range(d - 1, -1, -1):
        dp = dp * den
        acc = acc * num + C[k] * dp
    return acc, d


P, Q, e, f, m, q, y, z = [G[n] for n in ['hMp', 'hMpp', 'hE', 'hF', 'hME', 'hMpE', 'hMppF', 'hMpF']]
s, u, v, t = G['s'], G['u'], G['v'], G['sig']
g1 = P*Q*(e*z+f*z-m*y-m*z-y*z) + P*(e*f*z+e*y*z-2*f*m*y-f*m*z-m*y*z) + Q*(e*f*z-f*m*y-m*y*z)
g0 = P*Q*(e*z+f*z+z*z) + P*e*f*z + Q*(e*f*z+e*z*z)
kap = P*Q*z + P*(f*z+y*z) + Q*f*z
nu = e*kap - g1


def caseA(p, degs=None):
    out = []
    for var, num, den in (('hMpE', m*y*s, z), ('s', g0+t, g1), ('hE', nu+v, kap), ('hMppF', f+u, ONE)):
        p, d = subst(p, var, num, den); out.append(d)
    if degs is not None:
        degs.extend(out)
    return p


def caseB(p, degs=None):
    out = []
    for var, num, den in (('hMpE', m*y*s, z), ('s', g0*(e+m)*u + g1*(e*f+2*e*z)*t, g1*(e+m)*u*(1+t)),
                          ('hE', m*(u+y+z)+v, z), ('hF', y+u, ONE)):
        p, d = subst(p, var, num, den); out.append(d)
    if degs is not None:
        degs.extend(out)
    return p
