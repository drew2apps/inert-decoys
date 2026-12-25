"""Independent check of the load identity  chi_full = q*p - (delta*q + b^T adj(l-D) c) * r_X
(i.e. q [p + g r_X], g = -delta - b^T (l-D)^{-1} c) for partner types NOT used by the study,
plus (a) a fully symbolic block-matrix proof check and (b) the degree/zero bookkeeping."""
import random, sys
from fractions import Fraction as Fr
import sympy as sp
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from check_lib import *

l = sp.symbols('l')
def P(co): return sum(sp.Rational(c.numerator, c.denominator)*l**i for i, c in enumerate(co))

# (a) symbolic: core 3x3, partner 2x2, coupling only via row/col of X = index 0
a = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f'a{i}{j}'))
D = sp.Matrix(2, 2, lambda i, j: sp.Symbol(f'd{i}{j}'))
b = sp.Matrix(1, 2, lambda i, j: sp.Symbol(f'b{j}')); c = sp.Matrix(2, 1, lambda i, j: sp.Symbol(f'c{i}'))
dl = sp.Symbol('delta')
J = sp.zeros(5, 5); J[:3, :3] = a; J[0, 0] += dl; J[0, 3:] = b; J[3:, 0] = c; J[3:, 3:] = D
lhs = (l*sp.eye(5) - J).det()
q = (l*sp.eye(2) - D).det(); p = (l*sp.eye(3) - a).det(); rX = (l*sp.eye(2) - a[1:, 1:]).det()
rhs = q*p - (dl*q + (b*(l*sp.eye(2) - D).adjugate()*c)[0, 0])*rX
print('(a) symbolic block identity:', sp.expand(lhs - rhs) == 0)

# (b) exact tests, DFC core + partner types different from the study's
DFC = [({'M0':1,'E':1},{'M0E':1},'bE0'), ({'M0E':1},{'M1':1,'E':1},'cE0'),
       ({'M1':1,'E':1},{'M1E':1},'bE1'), ({'M1E':1},{'M2':1,'E':1},'cE1'),
       ({'M2':1,'F':1},{'M2F':1},'bF2'), ({'M2F':1},{'M1':1,'F':1},'cF2'),
       ({'M1':1,'F':1},{'M1F':1},'bF1'), ({'M1F':1},{'M0':1,'F':1},'cF1')]
CORE = ['M0','M1','M2','E','F','M0E','M1E','M2F','M1F']
def partner(kind, X):
    if kind == 'convert':   # X is SUBSTRATE of a partner enzyme H; product Y returns spontaneously
        return [({X:1,'H':1},{'XH':1},'p1'), ({'XH':1},{'Y':1,'H':1},'p2'), ({'Y':1},{X:1},'p3')]
    if kind == 'chain':     # two-step binding X+Z <-> XZ <-> XZ2 (isomerisation)
        return [({X:1,'Z':1},{'XZ':1},'p1'), ({'XZ':1},{X:1,'Z':1},'p2'), ({'XZ':1},{'XZ2':1},'p3'), ({'XZ2':1},{'XZ':1},'p4')]
    if kind == 'dimer':     # 2X <-> X2 (homodimer decoy, nonlinear in X)
        return [({X:2},{'X2':1},'p1'), ({'X2':1},{X:2},'p2')]
def pflux(kind, r):
    f1, f2 = r(), r()
    if kind == 'convert': return {'p1':f1,'p2':f1,'p3':f1}
    if kind == 'chain': return {'p1':f1+f2,'p2':f1+f2- f2,'p3':f2,'p4':f2} if False else {'p1':f1,'p2':f1,'p3':f2,'p4':f2}
    if kind == 'dimer': return {'p1':f1,'p2':f1}
random.seed(7); rnd = lambda: Fr(random.randint(1, 30), random.randint(1, 30))
ok = 0; info = []
for kind in ['convert', 'chain', 'dimer']:
    for X in ['M2', 'E', 'M1E']:
        rx = DFC + partner(kind, X); sps = CORE + [s for s in species(rx) if s not in CORE]
        x = {s: rnd() for s in sps}; a_, b_ = rnd(), rnd()
        v = {'bE0':a_,'cE0':a_,'bF1':a_,'cF1':a_,'bE1':b_,'cE1':b_,'bF2':b_,'cF2':b_, **pflux(kind, rnd)}
        assert is_steady(rx, sps, v) and is_steady(DFC, CORE, v)
        Jf = jacobian(rx, sps, x, v); Jc = jacobian(DFC, CORE, x, v)
        k = CORE.index(X); m = len(sps); part = list(range(9, m))
        delta = Jf[k][k] - Jc[k][k]
        # block-structure check
        assert all(Jf[i][j] == Jc[i][j] for i in range(9) for j in range(9) if (i, j) != (k, k))
        assert all(Jf[i][j] == 0 for i in range(9) for j in part if i != k)
        assert all(Jf[j][i] == 0 for i in range(9) for j in part if i != k)
        Dm = sp.Matrix([[sp.Rational(Jf[i][j].numerator, Jf[i][j].denominator) for j in part] for i in part])
        bv = sp.Matrix([[sp.Rational(Jf[k][j].numerator, Jf[k][j].denominator) for j in part]])
        cv = sp.Matrix([[sp.Rational(Jf[j][k].numerator, Jf[j][k].denominator)] for j in part])
        qq = (l*sp.eye(len(part)) - Dm).det(); adjt = (bv*(l*sp.eye(len(part)) - Dm).adjugate()*cv)[0, 0]
        pp = P(cpoly(Jc)); rr = P(cpoly(submat(Jc, [i for i in range(9) if i != k])))
        dd = sp.Rational(delta.numerator, delta.denominator)
        rhs = sp.expand(qq*pp - (dd*qq + adjt)*rr); lhs = sp.expand(P(cpoly(Jf)))
        good = sp.expand(lhs - rhs) == 0; ok += good
        g = sp.cancel(-(dd*qq + adjt)/qq)
        g0 = g.subs(l, 0)
        cfull = rank_cons(rx, sps)
        info.append((kind, X, good, 'g(0)=', g0, 'c_full=', cfull, 'mult0(q)=', sp.Poly(qq, l).as_expr().as_poly(l).all_coeffs()[::-1].index(next(z for z in sp.Poly(qq, l).all_coeffs()[::-1] if z != 0))))
for t in info: print(*t)
print('(b) identity exact in', ok, 'of', len(info), 'new-partner cases')

# (c) a partner with NO conservation (inflow/outflow of X): g(0) != 0, identity holds, but X leaves its conservation law
rx = DFC + [({}, {'M2':1}, 'in'), ({'M2':1}, {}, 'out')]
x = {s: rnd() for s in CORE}; f = rnd(); a_, b_ = rnd(), rnd()
v = {'bE0':a_,'cE0':a_,'bF1':a_,'cF1':a_,'bE1':b_,'cE1':b_,'bF2':b_,'cF2':b_, 'in': f, 'out': f}
Jf = jacobian(rx, CORE, x, v); Jc = jacobian(DFC, CORE, x, v); k = 2
dd = Jf[k][k] - Jc[k][k]
lhs = sp.expand(P(cpoly(Jf))); rhs = sp.expand(P(cpoly(Jc)) - sp.Rational(dd.numerator, dd.denominator)*P(cpoly(submat(Jc, [0,1,3,4,5,6,7,8]))))
print('(c) open partner (in/out of M2): identity', sp.expand(lhs - rhs) == 0, ' g(0) =', -dd, ' zero roots of chi:',
      next(i for i, z in enumerate(cpoly(Jf)) if z != 0))
