"""Exact model of the slow-binder example: dual futile cycle (DFC) + inert decoy Z on MpE.
Species (M,Mp,Mpp,E,F,ME,MpE,MppF,MpF), rate constants k=(2,1,1,1/4,1/2,1/8,16,4).
Decoy: MpE + Z <-> MpEZ, (kon,koff) = eps*(1/148,1/74), Z_tot = 16.
Extended totals: substrate 85/4, kinase 16, phosphatase 6, Z 16.
Slow variable u = [MpEZ]; on the critical manifold the core is at steady state with
substrate total 85/4 - u, kinase total 16 - u, phosphatase total 6.
Steady states are parametrised by (q, E) with q = [Mp]."""
import sympy as sp
q, E, F = sp.symbols('q E F', positive=True)
k = [sp.Integer(2), 1, 1, sp.Rational(1, 4), sp.Rational(1, 2), sp.Rational(1, 8), 16, 4]
names = ['M', 'Mp', 'Mpp', 'E', 'F', 'ME', 'MpE', 'MppF', 'MpF']
R = [({'M':1,'E':1},{'ME':1}),({'ME':1},{'Mp':1,'E':1}),({'Mp':1,'E':1},{'MpE':1}),({'MpE':1},{'Mpp':1,'E':1}),
     ({'Mpp':1,'F':1},{'MppF':1}),({'MppF':1},{'Mp':1,'F':1}),({'Mp':1,'F':1},{'MpF':1}),({'MpF':1},{'M':1,'F':1})]
KON, KOFF, ZT = sp.Rational(1, 148), sp.Rational(1, 74), sp.Integer(16)
Fq = (6 - 8*q*E)/(1 + 4*q)             # from the phosphatase total
def state(qv=q, Ev=E):
    Fv = Fq.subs({q: qv, E: Ev})
    return dict(M=8*qv*Fv/Ev, Mp=qv, Mpp=2*qv*Ev/Fv, E=Ev, F=Fv, ME=16*qv*Fv, MpE=4*qv*Ev, MppF=8*qv*Ev, MpF=4*qv*Fv)
X = state()
# substrate total minus kinase total = 85/4 - 16 = 21/4 (independent of u)
ceq = X['M'] + X['Mp'] + X['Mpp'] + X['MppF'] + X['MpF'] - X['E'] - sp.Rational(21, 4)
P = sp.Poly(sp.numer(sp.together(ceq)), q, E)          # curve S: P(q,E) = 0 with q,E,F > 0
U = sp.expand(16 - (X['E'] + X['ME'] + X['MpE']))       # slow variable on S (rational in q,E)
G = sp.together(KON*X['MpE']*(ZT - U) - KOFF*U)        # slow vector field du/dtau
