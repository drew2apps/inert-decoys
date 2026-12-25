"""Exact treatment of u_s = 16 - 6 sqrt(2), where both parametrisations are singular for one state each."""
import os, sys; OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))), 'out', 'slowflow'); os.makedirs(OUT, exist_ok=True); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp, json, flint, numpy as np
from model import *
from alg_tools import to_arb, sgn
flint.ctx.prec = 400
s2 = sp.sqrt(2); us = 16 - 6*s2
def A_(e):
    e = sp.nsimplify(e) if not isinstance(e, sp.Basic) else e
    if e.is_Rational: return to_arb(e)
    if e.is_Add: return sum((A_(a) for a in e.args), flint.arb(0))
    if e.is_Mul:
        out = flint.arb(1)
        for a in e.args: out *= A_(a)
        return out
    if e.is_Pow:
        b, x = e.args
        if x == sp.Rational(1, 2): return A_(b).sqrt()
        if x.is_Integer: return A_(b)**int(x)
    raise ValueError(str(e))
log = {}
detJexpr = J.det(method='berkowitz')
def eval_state(st):
    vals = {M: st['M'], Mp: st['Mp'], E: st['E'], F: st['F'], ME: st['ME'], MppF: st['MppF'], u: A_(us)}
    def ev(e):
        Pl = sp.Poly(sp.expand(e), M, Mp, E, F, ME, MppF, u)
        tot = flint.arb(0)
        for mon, c in Pl.terms():
            t = to_arb(c)
            for var, k in zip([M, Mp, E, F, ME, MppF, u], mon): t *= vals[var]**k
            tot += t
        return tot
    res = [ev(f) for f in Fld]
    others = {'MpE': ev(MpE), 'MpF': ev(MpF), 'Mpp': ev(Mpp)}
    return {'field_contains_0': all(x.contains(0) for x in res),
            'all_species_positive': all(v > 0 for v in [st['M'], st['Mp'], st['E'], st['F'], st['ME'], st['MppF']] + list(others.values())),
            'detJ_sign': sgn(ev(detJexpr)), 'w_ME_sign': sgn(ev(w_ME)), 'w_MpE_sign': sgn(ev(w_MpE)),
            'r=E/F': str(st['E']/st['F']), 'ME': str(st['ME'])}
states = []
# (a) states with Delta(p) != 0: roots of P(p,u_s), exact factorisation over Q(sqrt 2)
Pus = sp.expand(P.as_expr().subs(u, us))
c, fl = sp.factor_list(Pus, p, extension=s2)
log['P_at_us_factorisation'] = [[str(f), m] for f, m in fl]
pole = 1/(8*s2 - 4)
for f, m in fl:
    if sp.degree(f, p) == 1 and sp.simplify(sp.solve(f, p)[0] - pole) == 0:
        log['linear_factor_is_pole'] = True; continue
    for root in sp.solve(f, p):
        root = sp.nsimplify(sp.radsimp(root))
        if not root.is_real: continue
        Ds_ = 1 + 8*root - 112*root**2
        Ee = sp.radsimp(((1+4*root)*(16-us) - 16*root*6)/Ds_); Fe = sp.radsimp(((1+4*root)*6 - 8*root*(16-us))/Ds_)
        pa, Ea, Fa = A_(root), A_(Ee), A_(Fe)
        if not (pa > 0 and Ea > 0 and Fa > 0):
            assert pa < 0 or Ea < 0 or Fa < 0
            states.append({'source': 'p-param root %s' % root, 'valid': False}); continue
        st = {'Mp': pa, 'E': Ea, 'F': Fa, 'M': 8*pa*Fa/Ea, 'ME': 16*pa*Fa, 'MppF': 8*pa*Ea}
        d = eval_state(st); d['source'] = 'p-param, p = %s' % root; d['valid'] = True; states.append(d)
# (b) states with p = pole: E,F on a line; r = E/F solves a cubic
rr = sp.symbols('r', positive=True)
p0 = pole
Fp = 6/(p0*(8*s2 + 8*rr))
eq = sp.expand(sp.radsimp((p0*(8/rr + 1 + 2*rr) + Fp*p0*(20 + 12*rr) - (sp.Rational(85, 4) - us)) * rr * (8*s2 + 8*rr)))
cub = sp.Poly(eq, rr)
log['pole_cubic_degree'] = cub.degree()
cs = [complex(sp.N(cc, 30)) for cc in cub.all_coeffs()]
apx = sorted(z.real for z in np.roots(cs) if abs(z.imag) < 1e-9)
log['pole_cubic_real_roots_float'] = apx
coef = [A_(sp.radsimp(cc)) for cc in cub.all_coeffs()]
def cv(x):
    t = flint.arb(0)
    for cc in coef: t = t*x + cc
    return t
disc_c = sp.discriminant(cub.as_expr(), rr)
log['pole_cubic_discriminant_sign'] = sgn(A_(sp.radsimp(disc_c)))   # >0: three real roots
nreal_cert = 0
for a in apx:
    lo, hi = to_arb(sp.nsimplify(a - 1e-8, rational=True)), to_arb(sp.nsimplify(a + 1e-8, rational=True))
    assert sgn(cv(lo)) != sgn(cv(hi)); nreal_cert += 1
    rb = lo.union(hi)
    F_ = 6/(A_(p0)*(8*A_(s2) + 8*rb)); E_ = rb*F_
    if not (rb > 0 and F_ > 0):
        states.append({'source': 'pole, r in [%s,%s]' % (lo, hi), 'valid': False}); continue
    pa = A_(p0)
    st = {'Mp': pa, 'E': E_, 'F': F_, 'M': 8*pa*F_/E_, 'ME': 16*pa*F_, 'MppF': 8*pa*E_}
    d = eval_state(st); d['source'] = 'pole p0, r in [%s, %s]' % (lo.mid(), hi.mid()); d['valid'] = True; states.append(d)
log['pole_cubic_real_roots_certified'] = nreal_cert
log['states'] = states
log['n_valid'] = sum(1 for s in states if s['valid'])
for s in states: print(s)
print('n_valid', log['n_valid'], 'cubic disc sign', log['pole_cubic_discriminant_sign'], 'certified real roots', nreal_cert)
json.dump(log, open(os.path.join(OUT, 'ss_us.json'), 'w'), indent=1, default=str)
