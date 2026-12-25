"""Independent elimination (a third parametrisation, different from r = E/F and from p).
Unknowns p=[Mp], E, F > 0; layer totals (85/4-u, 16-u, 6) (ME/MpE decoy family).
Steady-state relations derived here from the reactions with b_i=0:
 ME=(a1/k1)ME... : ME = 2 M E, MpE = 4 Mp E, MppF = 4 Mpp F, MpF = 4 Mp F, k1 ME = l1 MpF, k2 MpE = l2 MppF."""
import os, sys; OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))), 'out', 'slowflow'); os.makedirs(OUT, exist_ok=True); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp, json, time
t0 = time.time()
M, p, Mpp, E, F, u = sp.symbols('M p Mpp E F u')
a1, k1, a2, k2, a3, l2, a4, l1 = [sp.Rational(x) for x in ('2', '1', '1', '1/4', '1/2', '1/8', '16', '4')]
ME = a1 * M * E / k1; MpE = a2 * p * E / k2; MppF = a3 * Mpp * F / l2; MpF = a4 * p * F / l1
solM = sp.solve(sp.Eq(k1 * ME, l1 * MpF), M)[0]; solMpp = sp.solve(sp.Eq(k2 * MpE, l2 * MppF), Mpp)[0]
sub = {M: solM, Mpp: solMpp}
sp_ = {k: sp.simplify(v.subs(sub)) for k, v in dict(M=M, Mpp=Mpp, ME=ME, MpE=MpE, MppF=MppF, MpF=MpF).items()}
print('species in (p,E,F):', sp_)
ST, ET, FT = sp.Rational(85, 4) - u, 16 - u, sp.Integer(6)
GE = E + sp_['ME'] + sp_['MpE'] - ET
GF = F + sp_['MppF'] + sp_['MpF'] - FT
GS = sp_['M'] + p + sp_['Mpp'] + sp_['ME'] + sp_['MpE'] + sp_['MppF'] + sp_['MpF'] - ST
print('GE', sp.expand(GE)); print('GF', sp.expand(GF))
# p from GF (linear in p): p = (6-F)/(8E+4F)
ps = sp.solve(GF, p)[0]; print('p =', ps)
A1 = sp.factor(sp.together(GE.subs(p, ps))); A2 = sp.factor(sp.together(GS.subs(p, ps)))
A1n = sp.numer(A1); A2n = sp.numer(A2)
print('A1 numer', sp.factor(A1n)); print('A2 numer factor', sp.factor(A2n))
out = dict(A1=str(sp.expand(A1n)), A2=str(sp.expand(A2n)), p=str(ps))
json.dump(out, open(os.path.join(OUT, 'elim_base.json'), 'w'))
print('s', time.time() - t0)
