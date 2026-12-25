"""nonosc Prop. 3.7, the closed form of Thm 3.1: mu0 at the rate constants of Example main, S_T = 85/4, c = 3/8, in exact
rational arithmetic, by two independent implementations (checks/scarce/formula.py and checks/scarce/indep_eps0.py, written
separately from the formula of Thm 3.1): mu0 = 49/498906526396 (about 9.82e-11); and for the class shape of the fold class
at u2 (S_T = 85/4 - u2, c = 6/(16 - u2), u2 replaced by 8.685742456) about 2.27e-10.
Planted control --plant kbar: the catalytic constant l1 = 4 -> 5 in the first implementation: the two must disagree.
usage: python3 -I scarce_mu0.py [--plant kbar]"""
import sys, os
from fractions import Fraction as Fr
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, 'checks', 'scarce'))
from lib import runinfo as RI
import formula as F1
src = open(os.path.join(ROOT, 'checks', 'scarce', 'indep_eps0.py')).read().split('\nF_=F')[0]
ns = {}; exec(compile(src, 'indep_eps0', 'exec'), ns); eps0_2 = ns['eps0']
plant = sys.argv[sys.argv.index('--plant') + 1] if '--plant' in sys.argv else None
a, b, k = (2, 1, Fr(1, 2), 16), (0, 0, 0, 0), (1, Fr(1, 4), Fr(1, 8), 4 if plant != 'kbar' else 5)
k2 = (1, Fr(1, 4), Fr(1, 8), 4)
m1 = F1.eps0_formula(a, b, k, Fr(85, 4), Fr(3, 8)); m2 = eps0_2(a, b, k2, Fr(85, 4), Fr(3, 8))[0]
uA = Fr(8685742456, 10 ** 9)
f1 = F1.eps0_formula(a, b, k2, Fr(85, 4) - uA, 6 / (16 - uA)); f2 = eps0_2(a, b, k2, Fr(85, 4) - uA, 6 / (16 - uA))[0]
RI.log('mu0 (example class): %s and %s;  fold-class shape: %.4g and %.4g' % (m1, m2, float(f1), float(f2)))
ok = m1 == m2 == Fr(49, 498906526396) and f1 == f2 and abs(float(f1) - 2.27e-10) < 0.005e-10
RI.finish(ok, mu0=str(m1), mu0_fold=float(f1), plant=plant)
