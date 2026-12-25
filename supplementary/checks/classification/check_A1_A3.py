"""Independent checks of claims (1) and (3). Run: python3 -I check_A1_A3.py seed"""
import sys, random, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from exact_tools import RI, fires_exact, sample_points, u
random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
a, b, om = sp.symbols('alpha beta omega', positive=True)
P, Rr = sp.symbols('P R')  # values p(iw), r(iw)
# --- A1 identity, symbolic
t = (sp.I*om + b) / (sp.I*om + b + a)
pt = Rr + t*(P - Rr)
print('A1 identity residual:', sp.simplify((sp.I*om + b + a)*pt - ((sp.I*om + b)*P + a*Rr)))
# Mobius: t = 1/(1-Phi) with Phi = -a/(i om + b) (quadrant criterion)
Phi = -a/(sp.I*om + b)
print('t == 1/(1-Phi):', sp.simplify(t - 1/(1 - Phi)))
# Image of (a,b)>0: |t-1/2|<1/2 and Im t>0 symbolic
x = sp.simplify(sp.Abs(t - sp.Rational(1, 2))**2 - sp.Rational(1, 4))
print('|t-1/2|^2-1/4 =', sp.factor(sp.simplify(sp.expand_complex(x))))
print('Im t =', sp.factor(sp.simplify(sp.im(sp.expand_complex(t)))))
# inverse map exact on random t in H
bad = 0
for _ in range(2000):
    while True:
        tr = sp.Rational(random.randint(1, 999), 1000); ti = sp.Rational(random.randint(1, 499), 1000)
        tt = tr + sp.I*ti
        if (tr - sp.Rational(1, 2))**2 + ti**2 < sp.Rational(1, 4): break
    W = 1 - tt; om0 = sp.Rational(random.randint(1, 50), random.randint(1, 50))
    inv = sp.expand_complex(1/W)
    al = om0/sp.im(inv); be = al*(sp.re(inv) - 1)
    if not (al > 0 and be > 0): bad += 1; continue
    if sp.simplify((sp.I*om0 + be)/(sp.I*om0 + be + al) - tt) != 0: bad += 1
print('A1 inverse map failures on 2000 random t in H:', bad)
# boundary: t on the real segment (0,1) or the semicircle -> alpha or beta = 0 / infinite
# --- A3 rank one
r1bad = 0
for _ in range(400):
    p0 = sp.Rational(random.randint(-20, 20), random.randint(1, 9)); r0 = sp.Rational(random.randint(-20, 20), random.randint(1, 9))
    if p0 == 0 or r0 == 0: continue
    if fires_exact([1, p0], [1, r0]) != (p0 < 0 < r0): r1bad += 1
print('rank one: mismatches', r1bad)
# --- A3 rank two explicit criterion vs exact decision
def crit2(p1, p0, r1, r0):
    W = p1*r0 - p0*r1
    L = lambda x: W + (r1 - p1)*x
    B = p0 + r0 - p1*r1
    D = B*B - 4*p0*r0
    if p0*r0 < 0:
        up = (B + sp.sqrt(D))/2
        return W > 0 or L(up) > 0
    if p0*r0 > 0:
        if not (D > 0 and B > 0): return False
        um, up = (B - sp.sqrt(D))/2, (B + sp.sqrt(D))/2
        return max(L(um), L(up)) > 0
    return None
mism = []; n = 0; nf = 0
for _ in range(3000):
    c = [sp.Rational(random.randint(-30, 30), random.randint(1, 6)) for _ in range(4)]
    p1, p0, r1, r0 = c
    if p0 == 0 or r0 == 0: continue
    cr = crit2(p1, p0, r1, r0)
    ex = fires_exact([1, p1, p0], [1, r1, r0])
    n += 1; nf += ex
    if bool(cr) != ex: mism.append((p1, p0, r1, r0, cr, ex))
print('rank two: tested', n, 'fire', nf, 'mismatches', len(mism), mism[:5])
# rank two with J_ii<0-type data: p1>0,r1>0 sanity of paper's dichotomy at saddles
