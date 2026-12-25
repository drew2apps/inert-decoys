"""folds + T0 independently. Raw mass-action eqs (sympy->mpmath), fold by augmented Newton,
T0 by Gauss-Legendre in the Mpp-parametrisation of each outer arc."""
import os as _os
_HERE = _os.path.dirname(_os.path.abspath(__file__))
_STUDY = _os.environ.get('STUDY_DIR', _os.path.join(_HERE, '..', '..', 'studies', 'certified-cycle'))

import sympy as sp, mpmath as mp, json, time
mp.mp.dps = 35
X = sp.symbols('M Mp Mpp E F ME MpE MppF MpF'); u = sp.Symbol('u')
M,Mp,Mpp,E,F,ME,MpE,MppF,MpF = X
k = [2,1,1,sp.Rational(1,4),sp.Rational(1,2),sp.Rational(1,8),16,4]
v = [k[0]*M*E, k[1]*ME, k[2]*Mp*E, k[3]*MpE, k[4]*Mpp*F, k[5]*MppF, k[6]*Mp*F, k[7]*MpF]
core = [-v[0]+v[7], v[1]-v[2]+v[5]-v[6], v[3]-v[4], -v[0]+v[1]-v[2]+v[3], -v[4]+v[5]-v[6]+v[7], v[0]-v[1], v[2]-v[3], v[4]-v[5], v[6]-v[7]]
eqs = sp.Matrix([core[1], core[2], core[5], core[6], core[7], core[8],
       M+Mp+Mpp+ME+MpE+MppF+MpF - (sp.Rational(85,4)-u), E+ME+MpE-(16-u), F+MppF+MpF-6])
Jx = eqs.jacobian(X)
detJ = Jx.det(method='berkowitz')
gexpr = MpE*(16-u)/148 - u/74
lam = lambda e: sp.lambdify(list(X)+[u], e, 'mpmath')
Fe, Fj, Fd, Fg = lam(eqs), lam(Jx), lam(detJ), lam(gexpr)
aug = sp.Matrix(list(eqs)+[detJ]); augJ = aug.jacobian(list(X)+[u]); Fa, Faj = lam(aug), lam(augJ)
def newton(Ff, Jf, z, it=60):
    z = mp.matrix(z)
    for _ in range(it):
        r = mp.matrix(Ff(*z)); dz = mp.lu_solve(mp.matrix(Jf(*z)), r); z = z - dz
        if mp.norm(dz) < mp.mpf(10)**(-mp.mp.dps+5): break
    return z
def ss(uu, x0):
    z = mp.matrix(x0)
    for _ in range(80):
        r = mp.matrix(Fe(*(list(z)+[uu]))); dz = mp.lu_solve(mp.matrix(Fj(*(list(z)+[uu]))), r); z -= dz
        if mp.norm(dz) < mp.mpf(10)**(-30): break
    return list(z)
s8 = [[mp.mpf(t) for t in s] for s in json.load(open(_os.path.join(_HERE, 'ss8.json')))]
s8.sort(key=lambda s: s[2])
low, mid, high = s8
# continue high branch up in u toward fold A, low branch down toward fold B
def cont(x, u0, du, n):
    uu = mp.mpf(u0); best = (x, uu)
    for i in range(n):
        try:
            x2 = ss(uu+du, x)
            if all(t > 0 for t in x2) and abs(x2[2]-x[2]) < 0.3: x, uu = x2, uu+du; best = (x, uu)
            else: du /= 4
        except Exception: du /= 4
        if abs(du) < 1e-6: break
    return best
xA, uA0 = cont(high, 8, mp.mpf('0.05'), 400)
xB, uB0 = cont(low, 8, mp.mpf('-0.05'), 400)
# perturb toward middle to sit on the fold
fA = newton(Fa, Faj, xA+[uA0]); fB = newton(Fa, Faj, xB+[uB0])
print('fold A u =', mp.nstr(fA[9], 25), ' Mpp =', mp.nstr(fA[2], 15), ' g =', mp.nstr(Fg(*fA), 12))
print('fold B u =', mp.nstr(fB[9], 25), ' Mpp =', mp.nstr(fB[2], 15), ' g =', mp.nstr(Fg(*fB), 12))
# Mpp-parametrisation: unknowns z = (x without Mpp, u)
idx = [0,1,3,4,5,6,7,8]
def solve_at_mpp(m, zguess):
    def G(*z):
        x = list(z[:8]); x.insert(2, m); return Fe(*(x+[z[8]]))
    def GJ(*z):
        x = list(z[:8]); x.insert(2, m); J = mp.matrix(Fj(*(x+[z[8]])))
        out = mp.matrix(9, 9)
        for r in range(9):
            for c, i in enumerate(idx): out[r, c] = J[r, i]
            out[r, 8] = 1 if r in (6, 7) else 0      # d eqs/du
        return out
    z = newton(G, GJ, zguess); return z, GJ(*z)
def integrand_factory(zstart):
    cache = {'z': mp.matrix(zstart)}
    def h(m):
        z, J = solve_at_mpp(m, cache['z']); cache['z'] = z
        # dz/dm = -J^{-1} dG/dm ; dG/dm = column of Fj for Mpp
        x = list(z[:8]); x.insert(2, m)
        Jf = mp.matrix(Fj(*(x+[z[8]]))); col = mp.matrix([Jf[r, 2] for r in range(9)])
        dz = -mp.lu_solve(J, col)
        return dz[8]/Fg(*(x+[z[8]]))
    return h
def zof(f): return mp.matrix([f[i] for i in idx]+[f[9]])
# endpoints: high arc at u=uB, low arc at u=uA
xhB = ss(fB[9], high); xlA = ss(fA[9], low)
print('high arc at uB: Mpp=', mp.nstr(xhB[2], 15), ' low arc at uA: Mpp=', mp.nstr(xlA[2], 15))
t0 = time.time()
res = {}
for name, f, mend, zg in [('high', fA, xhB[2], zof(fA)), ('low', fB, xlA[2], zof(fB))]:
    vals = []
    for deg in (3, 4, 5):
        h = integrand_factory(zg)
        # integrate from fold Mpp to end Mpp; integrand analytic in Mpp (no fold of Mpp on the outer arc)
        mp.mp.dps = 35
        I = mp.quad(h, [f[2], (f[2]+mend)/2, mend], method='gauss-legendre', maxdegree=deg)
        vals.append(I); print(name, deg, mp.nstr(I, 25), round(time.time()-t0, 1), flush=True)
    res[name] = vals
T0 = abs(res['high'][-1]) + abs(res['low'][-1])
print('T0 =', mp.nstr(T0, 25), ' change between last two degrees:', mp.nstr(abs(res['high'][-1]-res['high'][-2])+abs(res['low'][-1]-res['low'][-2]), 3))
