import os, sys; OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))), 'out', 'slowflow'); os.makedirs(OUT, exist_ok=True); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp, json, time
t0 = time.time()
E, F, u = sp.symbols('E F u')
B = json.load(open(os.path.join(OUT, 'elim_base.json')))
L = dict(E=E, F=F, u=u); A1 = sp.sympify(B['A1'], locals=L); A2 = sp.sympify(B['A2'], locals=L)
R = sp.resultant(A1, A2, E)
fR = sp.factor_list(R)
print('Res_E factors:', [(sp.Poly(f, F).degree(), sp.Poly(f, u).degree(), m, str(f)[:80]) for f, m in fR[1]], 'const', fR[0])
# subresultant chain in E
P1 = sp.Poly(A1, E); P2 = sp.Poly(A2, E)
subs_ = sp.subresultants(P1, P2)
S1 = [s for s in subs_ if s.degree() == 1]
print('n subresultants', len(subs_), [s.degree() for s in subs_])
S1 = S1[0]; c1, c0 = S1.all_coeffs()
print('S1 c1 factor', sp.factor(c1)); print('S1 c0 factor', sp.factor(c0))
json.dump(dict(R=[(str(f), int(m)) for f, m in fR[1]], c1=str(c1), c0=str(c0)), open(os.path.join(OUT, 'elim_R.json'), "w"))
print('s', time.time() - t0)
