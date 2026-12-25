# Check that every chart substitution is a quotient of positive-coefficient polynomials (so the multiplier
# prod(denominator^degree) used by chart_check.py is positive, and the substituted variables are positive).
import json, sympy as sp, sys, os
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from charts import charts
NET=os.environ.get('NET','DFC')
d=json.load(open(f'{NET}_M.json'))
CH,vv,z=charts()
_D6=sp.factor(sp.sympify(d['D'][6])); _pre=sp.Mul(*[f**m for f,m in sp.factor_list(_D6)[1] if not any(str(s_).startswith('h') for s_ in f.free_symbols)])
print('positive prefactor of D6:',_pre)
D6s=sp.expand(sp.cancel(sp.sympify(d['D'][6])/_pre))
hME=vv['hME']; c1=sp.expand(sp.diff(D6s,hME)); c0=sp.expand(D6s-hME*c1)
# Assert the factorisation used in charts.py: c0 = hMpE*hMpF*e with e = hMp*hMppF*(hMpp-hE) - K2.
_h={n:vv[n] if n in vv else sp.Symbol(n) for n in ('hMp','hMpp','hE','hF','hMpE','hMppF','hMpF')}
_K2=_h['hE']*_h['hF']*_h['hMp']+_h['hE']*_h['hF']*_h['hMpp']+_h['hE']*_h['hMp']*_h['hMpp']+_h['hF']*_h['hMp']*_h['hMpp']
_e=_h['hMp']*_h['hMppF']*(_h['hMpp']-_h['hE'])-_K2
assert sp.expand(c0-_h['hMpE']*_h['hMpF']*_e)==0, 'c0 identity fails'
print('c0 identity: c0 = hMpE*hMpF*e  OK')
neg=lambda e: sum(1 for t in sp.Add.make_args(sp.expand(e)) if t.as_coeff_Mul()[0]<0)
print('c1 negative terms:',neg(c1)); bad=neg(c1)
for piece,(sub,newv) in CH.items():
    sub=dict(sub)
    if piece in ('P1a','P1b'):
        c0s=sp.together(c0.subs(sub)); c1s=sp.together(c1.subs(sub)); sub[hME]=sp.together((z-c0s)/c1s)
        n0,_=sp.fraction(c0s); print(piece,'c0 numerator negative-only check (c0 < 0):',neg(-n0)==0)
    for x,e in sub.items():
        n_,d_=sp.fraction(sp.together(e))
        print(piece,x,'numerator negative terms',neg(n_),'denominator negative terms',neg(d_)); bad+=neg(n_)+neg(d_)
print('ALL POSITIVE' if bad==0 else 'NOT ALL POSITIVE')
