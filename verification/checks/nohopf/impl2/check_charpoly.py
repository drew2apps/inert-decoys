"""Second implementation: reduced characteristic polynomial from an own 6x6 reduction + chart bijection check."""
import sympy as sp, time
from sympy.polys.matrices import DomainMatrix
t0=time.time()
d = MODEL_G; pn = d['pn']
P = sp.symbols(pn, positive=True); Pd = dict(zip(pn,P))
G = sp.Matrix(9,9, lambda i,j: sp.sympify(d['G'][i][j], locals=Pd))
Sp = ['A','B','C','E','F','U','V','X','Y']; ix = {s:i for i,s in enumerate(Sp)}
free = ['A','C','U','V','X','Y']
Z = sp.zeros(9,6)
for j,s in enumerate(free):
    Z[ix[s],j] = 1
Z[ix['E'],free.index('U')] = -1; Z[ix['E'],free.index('V')] = -1
Z[ix['F'],free.index('X')] = -1; Z[ix['F'],free.index('Y')] = -1
for s in free: Z[ix['B'],free.index(s)] = -1
L = sp.zeros(6,9)
for j,s in enumerate(free): L[j,ix[s]] = 1
# check J maps into S: conservation rows annihilate G
W = sp.Matrix([[0,0,0,1,0,1,1,0,0],[0,0,0,0,1,0,0,1,1],[1,1,1,0,0,1,1,1,1]])
print('W G == 0:', (W*G).is_zero_matrix, ' W Z == 0:', (W*Z).is_zero_matrix, ' L Z == I:', (L*Z)==sp.eye(6))
Jr = L*G*Z
lam = sp.Symbol('lam')
dom = sp.ZZ[tuple(P)]
DM = DomainMatrix.from_Matrix(Jr).convert_to(dom)
cp = DM.charpoly()          # coefficients [1, c1, ..., c6] of det(lam I - Jr)
cs = [sp.Poly(dom.to_sympy(x), *P) for x in cp]
print('charpoly time', round(time.time()-t0,1))
print('terms c0..c6:', [len(x.terms()) for x in cs], ' negatives:', [sum(1 for m,v in x.terms() if v<0) for x in cs])
# cross-check against full 9x9 at a random rational point: det(lam I - G) = lam^3 * g_red
import random
random.seed(7)
pt = {p: sp.Rational(random.randint(1,97), random.randint(1,97)) for p in P}
g9 = sp.Poly((lam*sp.eye(9)-G.subs(pt)).det(method='berkowitz'), lam)
gr = sp.Poly(sum(cs[k].as_expr().subs(pt)*lam**(6-k) for k in range(7))*lam**3, lam)
print('9x9 charpoly == lam^3 g_red at random point:', sp.expand(g9.as_expr()-gr.as_expr())==0)
# Vassena (4.3) negatives
a,b4,b10,c,e1,e4,f7,f10,u2,u3,v5,v6,x8,x9,y11,y12 = P
N5V = v6*y12*(b4*c*f10 + a*b10*e4)
N6V = v6*y12*((a+e1+u2+u3)*b4*c*f10 + (c+f7+x8+x9)*a*b10*e4 + a*c*e4*f10)
def neg(pl): return sp.Add(*[-v*sp.Mul(*[q**e for q,e in zip(P,m)]) for m,v in pl.terms() if v<0])
print('N5 == Vassena (4.3):', sp.expand(neg(cs[5])-N5V)==0, ' N6 == Vassena (4.3):', sp.expand(neg(cs[6])-N6V)==0)
MODEL_C = {'pn': pn, 'c': [dict(x.terms()) for x in cs]}
# ---- chart bijection (symbolic) ----
s_,r_,R1,R2,R3,R4 = sp.symbols('s r R1 R2 R3 R4', nonnegative=True)
chart = {u2:R1*u3, v5:R2*v6, x8:R3*x9, y11:R4*y12, e1:b10*(1+R1)*s_, e4:b4*(1+R4)*s_, f10:b10*(1+R2)*r_, f7:b4*(1+R3)*r_}
MA1 = u3*e1*b4*(y11+y12) - y12*e4*b10*(u2+u3); MA2 = v6*f10*b4*(x8+x9) - x9*f7*b10*(v5+v6)
print('chart satisfies MA1, MA2 identically:', sp.expand(MA1.subs(chart))==0, sp.expand(MA2.subs(chart))==0)
# inverse: given p>0 (u2,v5,x8,y11 >= 0) on MA set, R_i = ratio, s = e1/(b10(1+R1)), r = f10/(b10(1+R2)) and
# MA1 forces e4 = e1 b4 u3 (y11+y12)/(y12 b10 (u2+u3)) which must equal b4 (1+R4) s:
inv = {R1:u2/u3, R2:v5/v6, R3:x8/x9, R4:y11/y12}
sval = e1/(b10*(1+u2/u3)); rval = f10/(b10*(1+v5/v6))
e4_MA = sp.solve(MA1, e4)[0]; f7_MA = sp.solve(MA2, f7)[0]
print('MA1 solved e4 == chart e4 at inverse:', sp.simplify(e4_MA - (b4*(1+R4)*s_).subs(inv).subs(s_,sval))==0)
print('MA2 solved f7 == chart f7 at inverse:', sp.simplify(f7_MA - (b4*(1+R3)*r_).subs(inv).subs(r_,rval))==0)
print('total', round(time.time()-t0,1),'s')
