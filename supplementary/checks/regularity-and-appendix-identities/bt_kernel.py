"""At the NINE + MpE binder double-zero example (kon=1/148, koff=1/74, z=xz=8): algebraic multiplicity of 0 is 6
(4 conservation laws + double zero); check geometric multiplicity is 5 (so the double zero is a Jordan block)."""
import sympy as sp
k = [2, 1, 1, sp.Rational(1,4), sp.Rational(1,2), sp.Rational(1,8), 16, 4]
x = sp.symbols('y0:11'); kon, koff = sp.Rational(1,148), sp.Rational(1,74)
M, Mp, Mpp, E, F, ME, MpE, MppF, MpF, Z, MpEZ = x
r = [k[0]*M*E, k[1]*ME, k[2]*Mp*E, k[3]*MpE, k[4]*Mpp*F, k[5]*MppF, k[6]*Mp*F, k[7]*MpF]
b = kon*MpE*Z - koff*MpEZ
f = sp.Matrix([-r[0]+r[7], r[1]-r[2]+r[5]-r[6], r[3]-r[4], -r[0]+r[1]-r[2]+r[3], -r[4]+r[5]-r[6]+r[7],
               r[0]-r[1], r[2]-r[3]-b, r[4]-r[5], r[6]-r[7], -b, b])
pt = dict(zip(x, [1, sp.Rational(1,4), 1, 2, 1, 4, 2, 4, 1, 8, 8]))
assert all(e == 0 for e in f.subs(pt))
J = f.jacobian(x).subs(pt)
lam = sp.Symbol('lam'); chi = sp.Poly((lam*sp.eye(11) - J).det(), lam)
mult = next(i for i, c in enumerate(reversed(chi.all_coeffs())) if c != 0)
print('algebraic multiplicity of 0:', mult, '| geometric multiplicity:', 11 - J.rank())
# Restrict to the stoichiometric subspace S = image of the reaction vectors.
cols = [sp.Matrix(c) for c in [
    [-1,0,0,-1,0,1,0,0,0,0,0], [0,1,0,1,0,-1,0,0,0,0,0], [0,-1,0,-1,0,0,1,0,0,0,0], [0,0,1,1,0,0,-1,0,0,0,0],
    [0,0,-1,0,-1,0,0,1,0,0,0], [0,1,0,0,1,0,0,-1,0,0,0], [0,-1,0,0,-1,0,0,0,1,0,0], [1,0,0,0,1,0,0,0,-1,0,0],
    [0,0,0,0,0,0,-1,0,0,-1,1]]]
B = sp.Matrix.hstack(*cols); Bc = B.columnspace(); Bm = sp.Matrix.hstack(*Bc)
print('dim S =', Bm.shape[1], '| dim(ker J cap S) =', Bm.shape[1] - (J*Bm).rank())
