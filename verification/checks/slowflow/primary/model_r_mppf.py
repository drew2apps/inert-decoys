"""Second parametrisation of the layer steady states, by r = E/F (regular where the p-parametrisation is singular)."""
import os, sys; OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))), 'out', 'slowflow'); os.makedirs(OUT, exist_ok=True); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from model_mppf import *
r = sp.symbols('r')
rho = ET/FT
p_r = sp.cancel((rho - r)/(4*r + 16 - 4*rho - 8*rho*r))
F_r = sp.cancel(FT/(1 + 4*p_r + 8*p_r*r))
E_r = sp.cancel(r*F_r)
SUBS_R = {M: 8*p_r*F_r/E_r, Mp: p_r, E: E_r, F: F_r, ME: 16*p_r*F_r, MppF: 8*p_r*E_r}
def at_ss_r(expr):
    return sp.cancel(sp.together(expr.subs(SUBS_R)))
