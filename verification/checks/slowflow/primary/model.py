"""Exact model of the DFC layer family and the slow-decoy system (decoy on ME or MpE).
Paper rates (a1,k1,a2,k2,a3,l2,a4,l1) = (2,1,1,1/4,1/2,1/8,16,4), b_i = 0.
Layer family theta(u) = (S_T,E_T,F_T) = (85/4-u, 16-u, 6); decoy Z_T = 16, (kon,koff) = eps*(1/148,1/74)."""
import os, sys; OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))), 'out', 'slowflow'); os.makedirs(OUT, exist_ok=True); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
R = sp.Rational
a1,k1,a2,k2,a3,l2,a4,l1 = R(2),R(1),R(1),R(1,4),R(1,2),R(1,8),R(16),R(4)
if os.environ.get('SLOWFLOW_PLANT') == 'rate':   # planted control: wrong rate constant
    k2 = R(1,5)
KON, KOFF, ZT = R(1,148), R(1,74), R(16)
u, p = sp.symbols('u p')
M,Mp,E,F,ME,MppF = sp.symbols('M Mp E F ME MppF')
X = [M,Mp,E,F,ME,MppF]
ST, ET, FT = R(85,4)-u, 16-u, R(6)
MpE = ET - E - ME
MpF = FT - F - MppF
Mpp = ST - M - Mp - ME - MpE - MppF - MpF
def rates(M,Mp,Mpp,E,F,ME,MpE,MppF,MpF):
    return [a1*M*E, k1*ME, a2*Mp*E, k2*MpE, a3*Mpp*F, l2*MppF, a4*Mp*F, l1*MpF]
v = rates(M,Mp,Mpp,E,F,ME,MpE,MppF,MpF)
# layer field on the six kept coordinates
Fld = [-v[0]+v[7], v[1]-v[2]+v[5]-v[6], -v[0]+v[1]-v[2]+v[3], -v[4]+v[5]-v[6]+v[7], v[0]-v[1], v[4]-v[5]]
Fld = [sp.expand(f) for f in Fld]
def full_species_rhs(sp9):
    M_,Mp_,Mpp_,E_,F_,ME_,MpE_,MppF_,MpF_ = sp9
    w = rates(*sp9)
    return [-w[0]+w[7], w[1]-w[2]+w[5]-w[6], w[3]-w[4], -w[0]+w[1]-w[2]+w[3], -w[4]+w[5]-w[6]+w[7],
            w[0]-w[1], w[2]-w[3], w[4]-w[5], w[6]-w[7]]
# exact check: eliminated species get their own rates
_full = full_species_rhs([M,Mp,Mpp,E,F,ME,MpE,MppF,MpF])
assert sp.expand(sp.diff(MpE,E)*Fld[2] + sp.diff(MpE,ME)*Fld[4] - _full[6]) == 0
assert sp.expand(-Fld[3]-Fld[5] - _full[8]) == 0
# Mpp' must equal v4 - v5: Mpp = ST - M - Mp - ME - MpE - MppF - MpF
dMpp = -(Fld[0]+Fld[1]+Fld[4]) - (-(Fld[2]+Fld[4])) - Fld[5] - (-(Fld[3]+Fld[5]))
assert sp.expand(dMpp - _full[2]) == 0
# kept species match
for i,j in zip(range(6),[0,1,3,4,5,7]):
    assert sp.expand(Fld[i]-_full[j]) == 0
J = sp.Matrix(Fld).jacobian(X)
# decoy fluxes
w_ME  = KON*ME*(ZT-u) - KOFF*u
w_MpE = KON*MpE*(ZT-u) - KOFF*u
# steady-state parametrisation by p = [Mp]
Ds = (1+4*p)**2 - 128*p**2
Es = ((1+4*p)*ET - 16*p*FT)/Ds
Fs = ((1+4*p)*FT - 8*p*ET)/Ds
Ms = 8*p*Fs/Es
MEs = 16*p*Fs
MppFs = 8*p*Es
SUBS = {M:Ms, Mp:p, E:Es, F:Fs, ME:MEs, MppF:MppFs}
def at_ss(expr):
    return sp.cancel(sp.together(expr.subs(SUBS)))
# residual of the substrate law (the only remaining equation)
Mpp_s = 2*p*Es/Fs
sub_res = sp.cancel(sp.together(Ms + p + Mpp_s + MEs + 4*p*Es + MppFs + 4*p*Fs - ST))
num, den = sp.fraction(sub_res)
P = sp.Poly(sp.expand(num), p)
