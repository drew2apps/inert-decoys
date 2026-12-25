import os, sys; OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))), 'out', 'slowflow'); os.makedirs(OUT, exist_ok=True); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp, json, time
from model_r import *
t0=time.time()
Q = sp.expand(6*r**5 - 4*r**4*u**2 + 102*r**4*u - 650*r**4 - 8*r**3*u**2 + 123*r**3*u - 268*r**3 - 5*r**2*u**2 + 12*r**2*u + 236*r**2 - r*u**2 - 14*r*u - 72*r - 8*u + 128)
assert sp.cancel(sp.fraction(at_ss_r(Fld[3]))[0] - Q) == 0
pn, pd = sp.fraction(p_r); fn, fd = sp.fraction(F_r)
print('p =', sp.factor(pn), '/', sp.factor(pd)); print('F =', sp.factor(fn), '/', sp.factor(fd))
detJ = J.det(method='berkowitz')
nJ, dJ = sp.fraction(at_ss_r(detJ)); print('detJ', time.time()-t0, 'den', sp.factor(dJ), flush=True)
nWME, dWME = sp.fraction(at_ss_r(w_ME)); nWMpE, dWMpE = sp.fraction(at_ss_r(w_MpE))
out = {'Q': str(Q), 'pn': str(sp.expand(pn)), 'pd': str(sp.expand(pd)), 'fn': str(sp.expand(fn)), 'fd': str(sp.expand(fd)),
       'nJ': str(sp.expand(nJ)), 'dJ': str(sp.expand(dJ)), 'nW_ME': str(sp.expand(nWME)), 'dW_ME': str(sp.expand(dWME)),
       'nW_MpE': str(sp.expand(nWMpE)), 'dW_MpE': str(sp.expand(dWMpE))}
items = [('disc', sp.discriminant(Q, r)), ('R_r0', Q.subs(r, 0))]
for nm, e in [('pn', pn), ('pd', pd), ('fn', fn), ('fd', fd), ('nJ', nJ), ('dJ', dJ), ('nW_ME', nWME), ('nW_MpE', nWMpE), ('dW_ME', dWME), ('dW_MpE', dWMpE)]:
    e = sp.expand(e)
    items.append(('R_'+nm, sp.resultant(Q, e, r) if sp.degree(e, r) > 0 else e))
for nm, e in items:
    c, fl = sp.factor_list(sp.Poly(sp.expand(e), u))
    out[nm] = {'const': str(c), 'factors': [[str(f.as_expr()), m] for f, m in fl]}
    print(nm, [(sp.degree(f.as_expr(), u), m, [round(float(x), 6) for x in sp.Poly(f, u).real_roots()]) for f, m in fl], flush=True)
json.dump(out, open(os.path.join(OUT, 'ss_alg_r.json'), 'w'), indent=1)
print('done', time.time()-t0)
