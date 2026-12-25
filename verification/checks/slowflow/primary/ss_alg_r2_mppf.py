import os, sys; OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))), 'out', 'slowflow'); os.makedirs(OUT, exist_ok=True); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp, json, time
from model_r_mppf import *
t0=time.time()
Q0 = sp.expand(6*r**5 - 4*r**4*u**2 + 102*r**4*u - 650*r**4 - 8*r**3*u**2 + 123*r**3*u - 268*r**3 - 5*r**2*u**2 + 12*r**2*u + 236*r**2 - r*u**2 - 14*r*u - 72*r - 8*u + 128)
Q = sp.factor(sp.fraction(at_ss_r(Fld[3]))[0]); print('Q', Q); Q = sp.expand(sp.fraction(at_ss_r(Fld[3]))[0])
for i,f in enumerate(Fld):
    n=sp.fraction(at_ss_r(f))[0]; print(i, 'zero' if n==0 else ('prop. to Q' if sp.cancel(n/Q).is_number else 'OTHER'))
pn, pd = sp.fraction(p_r); fn, fd = sp.fraction(F_r)
print('p =', sp.factor(pn), '/', sp.factor(pd)); print('F =', sp.factor(fn), '/', sp.factor(fd))
detJ = J.det(method='berkowitz')
nJ, dJ = sp.fraction(at_ss_r(detJ)); print('detJ', time.time()-t0, 'den', sp.factor(dJ), flush=True)
nWME, dWME = sp.fraction(at_ss_r(w_ME)); nWMpE, dWMpE = sp.fraction(at_ss_r(w_MpE))
out = {'Q': str(Q), 'pn': str(sp.expand(pn)), 'pd': str(sp.expand(pd)), 'fn': str(sp.expand(fn)), 'fd': str(sp.expand(fd)),
       'nJ': str(sp.expand(nJ)), 'dJ': str(sp.expand(dJ)), 'nW_ME': str(sp.expand(nWME)), 'dW_ME': str(sp.expand(dWME))
       }
items = [('disc', sp.discriminant(Q, r)), ('R_r0', Q.subs(r, 0))]
for nm, e in [('pn', pn), ('pd', pd), ('fn', fn), ('fd', fd), ('nJ', nJ), ('dJ', dJ), ('nW_ME', nWME), ('dW_ME', dWME)]:
    e = sp.expand(e)
    items.append(('R_'+nm, sp.resultant(Q, e, r) if sp.degree(e, r) > 0 else e))
for nm, e in items:
    c, fl = sp.factor_list(sp.Poly(sp.expand(e), u))
    out[nm] = {'const': str(c), 'factors': [[str(f.as_expr()), m] for f, m in fl]}
    print(nm, [(sp.degree(f.as_expr(), u), m, [round(float(x), 6) for x in sp.Poly(f, u).real_roots()]) for f, m in fl], flush=True)
json.dump(out, open(os.path.join(OUT, 'ss_alg_r_mppf.json'), 'w'), indent=1)
print('done', time.time()-t0)
