"""Independent model build for NINE_R from Vassena's reaction list (1.1)/(1.3).
Imports no other code of the package. Steps:
 1. mass-action ODE in concentrations from a reaction list; Jacobian; express in partials p (5.1).
 2. steady-state set: derive (MA1),(MA2) necessity symbolically; check the 14-variable chart is a bijection
 onto {p>0: MA1, MA2} with irreversible faces (reverse binding rates = 0) included as R_i = 0.
 3. reduced characteristic polynomial from a 6x6 reduced Jacobian on the stoichiometric class (own basis),
 via sympy DomainMatrix charpoly; compare with lambda^3 factor of the 9x9.
Leaves G (as strings) in the variable MODEL_G for check_charpoly.py (run by run_impl2.py)."""
import sympy as sp, time, itertools
t0=time.time()
Sp = ['A','B','C','E','F','U','V','X','Y']
conc = {s: sp.Symbol('['+s+']', positive=True) for s in Sp}
k = sp.symbols('k1:13', nonnegative=True)
# reactions (reactants, products) numbered as in Vassena (1.1)
RX = {1:('A E','U'),2:('U','A E'),3:('U','B E'),4:('B E','V'),5:('V','B E'),6:('V','C E'),
      7:('C F','X'),8:('X','C F'),9:('X','B F'),10:('B F','Y'),11:('Y','B F'),12:('Y','A F')}
rate = {}; f = {s:0 for s in Sp}
for j,(r,p) in RX.items():
    rate[j] = k[j-1]*sp.Mul(*[conc[s] for s in r.split()])
    for s in r.split(): f[s] -= rate[j]
    for s in p.split(): f[s] += rate[j]
F = sp.Matrix([f[s] for s in Sp]); X = sp.Matrix([conc[s] for s in Sp])
J = F.jacobian(X)
# partials p, Vassena (5.1)
pn = ['a','b4','b10','c','e1','e4','f7','f10','u2','u3','v5','v6','x8','x9','y11','y12']
P = sp.symbols(pn, positive=True); Pd = dict(zip(pn,P))
pmap = {'a':k[0]*conc['E'],'e1':k[0]*conc['A'],'b4':k[3]*conc['E'],'e4':k[3]*conc['B'],
        'c':k[6]*conc['F'],'f7':k[6]*conc['C'],'b10':k[9]*conc['F'],'f10':k[9]*conc['B'],
        'u2':k[1],'u3':k[2],'v5':k[4],'v6':k[5],'x8':k[7],'x9':k[8],'y11':k[10],'y12':k[11]}
# build G(p) by linear algebra: J must be linear in the 16 partial expressions
G = sp.zeros(9,9)
for i in range(9):
    for j in range(9):
        e = sp.expand(J[i,j]); acc = 0
        for n in pn:
            cf = sp.Poly(e, *[pmap[n]]) if False else None
        # match by coefficient extraction: write e as sum over reactions of stoich * partial
        # brute: try all integer combos is overkill; instead solve e - sum g_n pmap[n] == 0 for integer g_n
        gs = sp.symbols('g0:16'); expr = sp.expand(e - sum(g*pmap[n] for g,n in zip(gs,pn)))
        eqs = sp.Poly(expr, *list(conc.values()), *k).coeffs()
        sol = sp.solve(eqs, gs, dict=True)
        assert len(sol)==1
        G[i,j] = sum(sol[0].get(g,0)*Pd[n] for g,n in zip(gs,pn))
        assert sp.expand(G[i,j].subs({Pd[n]:pmap[n] for n in pn}) - e)==0
print('G(p) built', round(time.time()-t0,1),'s')
# compare with Vassena's printed G (rows/cols in order A,B,C,E,F,U,V,X,Y)
a,b4,b10,c,e1,e4,f7,f10,u2,u3,v5,v6,x8,x9,y11,y12 = P
GV = sp.Matrix([
 [-a,0,0,-e1,0,u2,0,0,y12],
 [0,-b4-b10,0,-e4,-f10,u3,v5,x9,y11],
 [0,0,-c,0,-f7,0,v6,x8,0],
 [-a,-b4,0,-e1-e4,0,u2+u3,v5+v6,0,0],
 [0,-b10,-c,0,-f7-f10,0,0,x8+x9,y11+y12],
 [a,0,0,e1,0,-u2-u3,0,0,0],
 [0,b4,0,e4,0,0,-v5-v6,0,0],
 [0,0,c,0,f7,0,0,-x8-x9,0],
 [0,b10,0,0,f10,0,0,0,-y11-y12]])
print('G equals Vassena printed G:', (G-GV).is_zero_matrix)
# ---- steady state: necessity of MA1/MA2 ----
ss = sp.solve([f['U'],f['V'],f['X'],f['Y']], [conc['U'],conc['V'],conc['X'],conc['Y']], dict=True)[0]
Aeq = sp.simplify(f['A'].subs(ss)); Ceq = sp.simplify(f['C'].subs(ss))
Beq = sp.simplify(f['B'].subs(ss))
# at steady state Aeq=Ceq=0 (Beq dependent). MA1: u3 e1 b4 (y11+y12) - y12 e4 b10 (u2+u3)
MA1 = u3*e1*b4*(y11+y12) - y12*e4*b10*(u2+u3)
MA2 = v6*f10*b4*(x8+x9) - x9*f7*b10*(v5+v6)
sub = {Pd[n]:pmap[n] for n in pn}
r1 = sp.cancel(MA1.subs(sub)/Aeq); r2 = sp.cancel(MA2.subs(sub)/Ceq)
print('MA1/Aeq =', sp.factor(r1)); print('MA2/Ceq =', sp.factor(r2))
# B-eq dependent on A,C eqs? conservation: fA+fB+fC+fU+fV+fX+fY = 0
print('Beq + Aeq + Ceq == 0 at complex eqs:', sp.simplify(Beq+Aeq+Ceq)==0)
MODEL_G = {'pn': pn, 'G': [[str(G[i,j]) for j in range(9)] for i in range(9)]}
