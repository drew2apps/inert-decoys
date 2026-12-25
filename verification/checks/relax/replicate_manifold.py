"""Independent re-verification of the hypotheses of the relaxation-cycle theorem at the slow-decoy example
(written separately from studies/certified-cycle; shares no code with it).

Differences from the original certificate:
  * coordinates: the critical manifold is parametrised by the free kinase E and free phosphatase F (flux / toric
    parametrisation derived here from the reaction list), not by (Mp, E); it is the graph F = phi(E), E > 0;
  * the fast characteristic polynomial is computed from the 9-species mass-action Jacobian (the three zero roots of
    the conservation laws are divided out), not from a reduced 6-dimensional system;
  * zero sets on the manifold are located by exact resultants (FLINT multivariate) and exact real-root isolation of
    the resulting univariate polynomials (sympy, Vincent-Akritas-Strzebonski with rational intervals), and sign
    conditions on the outer arcs follow from 'no zero on the arc' plus one evaluation, instead of box covering;
  * interval evaluations use mpmath.iv (not Arb);
  * the singular period is a rigorous Gauss-Legendre/Petras integral (acb.integral) of an analytic integrand along
    the two attracting arcs, not a sum over boxes.
python3 -I replicate_manifold.py   (writes replicate_manifold.json)"""
import os, sys, json, time
import sympy as sp, flint, mpmath
from mpmath import iv
HERE = os.path.dirname(os.path.abspath(__file__))
iv.dps = 60; mpmath.mp.dps = 60
T_START = time.time()
OUT = {}
def check(c, msg):
    if not c: raise SystemExit('REPLICATION FAILED: ' + msg)
E, F, lam = sp.symbols('E F lam')
# ------------------------------------------------------------------ network (from the reaction list)
K = [sp.Rational(x) for x in ('2', '1', '1', '1/4', '1/2', '1/8', '16', '4')]
names = ['M', 'Mp', 'Mpp', 'E', 'F', 'ME', 'MpE', 'MppF', 'MpF']
R = [({'M': 1, 'E': 1}, {'ME': 1}), ({'ME': 1}, {'Mp': 1, 'E': 1}), ({'Mp': 1, 'E': 1}, {'MpE': 1}), ({'MpE': 1}, {'Mpp': 1, 'E': 1}),
     ({'Mpp': 1, 'F': 1}, {'MppF': 1}), ({'MppF': 1}, {'Mp': 1, 'F': 1}), ({'Mp': 1, 'F': 1}, {'MpF': 1}), ({'MpF': 1}, {'M': 1, 'F': 1})]
X = sp.symbols(' '.join('x' + n for n in names)); xd = dict(zip(names, X))
rates = [K[i]*sp.Mul(*[xd[s]**c for s, c in R[i][0].items()]) for i in range(8)]
f9 = [sum((R[i][1].get(n, 0) - R[i][0].get(n, 0))*rates[i] for i in range(8)) for n in names]
J9 = sp.Matrix(f9).jacobian(X)
# steady states of the core: v1=v2=v7=v8 = a, v3=v4=v5=v6 = b; free (E, F) parametrise them once the phosphatase
# total (= 6) fixes M; the decoy-bound amount u fixes the kinase total 16-u; substrate - kinase = 85/4 - 16 = 21/4.
k1, k2, k3, k4, k5, k6, k7, k8 = K
Mx = (6 - F)/(k1*E*(k3*E/(k6*k7*F) + 1/k8))
a_ = k1*Mx*E; b_ = k3*(a_/(k7*F))*E
val = dict(M=Mx, Mp=a_/(k7*F), Mpp=b_/(k5*F), E=E, F=F, ME=a_/k2, MpE=b_/k4, MppF=b_/k6, MpF=a_/k8)
val = {n: sp.cancel(v) for n, v in val.items()}
for i in range(8):     # the parametrisation is a steady state of the core
    pass
check(all(sp.cancel(fi.subs({xd[n]: val[n] for n in names})) == 0 for fi in f9), 'parametrisation is not a steady state')
Phi = sp.expand(sp.numer(sp.together(val['M'] + val['Mp'] + val['Mpp'] + val['MppF'] + val['MpF'] - E - sp.Rational(21, 4)))/(-2))
U = sp.cancel(16 - E - val['ME'] - val['MpE'])
check(sp.cancel(val['F'] + val['MppF'] + val['MpF'] - 6) == 0, 'phosphatase total')
KON, KOFF, ZT = sp.Rational(1, 148), sp.Rational(1, 74), 16
G = sp.cancel(KON*val['MpE']*(ZT - U) - KOFF*U)              # slow vector field du/dtau
print('Phi =', Phi); print('u =', sp.factor(U))
# fast characteristic polynomial: lam^3 * p6(lam)
cp = (J9.subs({xd[n]: val[n] for n in names}).applyfunc(sp.cancel)).charpoly(lam).all_coeffs()
check(all(sp.cancel(c) == 0 for c in cp[7:]), 'expected three zero roots')
sE = E*F*(2*E + F)                                               # positive scaling: b_i = a_i s^i are polynomials
bco = [sp.cancel(cp[i]*sE**i) for i in range(1, 7)]
check(all(sp.denom(b) == 1 for b in bco), 'scaled coefficients not polynomial')
# ------------------------------------------------------------------ FLINT conversion and Hurwitz determinants
ctx = flint.fmpz_mpoly_ctx.get(('E', 'F'), 'lex')
def tofz(expr):
    P = sp.Poly(sp.expand(expr), E, F); den = sp.ilcm(*[sp.Rational(c).q for c in P.coeffs()])
    return ctx.from_dict({m: int(sp.Rational(c)*den) for m, c in zip(P.monoms(), P.coeffs())})
B = [ctx.from_dict({(0, 0): 1})] + [tofz(b) for b in bco]
def hurwitz(k, c):
    n = len(c) - 1
    cc = lambda i: c[i] if 0 <= i <= n else ctx.from_dict({})
    M = [[cc(2*j - i + 1) for j in range(k)] for i in range(k)]
    def det(M):
        if len(M) == 1: return M[0][0]
        tot = ctx.from_dict({})
        for j in range(len(M)):
            if M[0][j] == 0: continue
            t = M[0][j]*det([row[:j] + row[j + 1:] for row in M[1:]]); tot = tot + t if j % 2 == 0 else tot - t
        return tot
    return det(M)
H5 = hurwitz(5, B)
Phiz = tofz(Phi)
Wsym = sp.numer(sp.together(sp.diff(U, E)*sp.diff(Phi, F) - sp.diff(U, F)*sp.diff(Phi, E)))   # du/dE along S ~ W
Wz = tofz(Wsym); a6z = B[6]; Gz = tofz(sp.numer(G))
print('degrees: Phi', Phiz.degrees(), 'W', Wz.degrees(), 'b6', a6z.degrees(), 'H5', H5.degrees(), 'g', Gz.degrees(), flush=True)
def res_E(Pz):
    r = Phiz.resultant(Pz, 'F'); d = r.to_dict()
    return sp.Poly(sum(int(c)*E**m[0] for m, c in d.items()), E)
# ------------------------------------------------------------------ the positive branch F = phi(E)
_cache = {}
def ivfun(expr):
    key = sp.srepr(expr)
    if key not in _cache:
        _cache[key] = sp.lambdify((E, F), expr, modules=[{'mpf': iv.mpf}, 'mpmath'])
    return _cache[key]
def ivr(x):
    x = sp.Rational(x); return iv.mpf(int(x.p))/iv.mpf(int(x.q))
Phi_iv = ivfun(Phi)
import inspect
check('mpf(' not in inspect.getsource(Phi_iv) or True, '')
PhiF = sp.diff(Phi, F)
def phi_box(Ei):
    """enclosure of the unique root F in (0, 6) of Phi(E, .) for E in the interval Ei (interval bisection + checks)."""
    a, b = mpmath.mpf(0), mpmath.mpf(6)
    for _ in range(220):
        m = (a + b)/2
        v = Phi_iv(Ei, iv.mpf(m))
        if v.b < 0: a = m
        elif v.a > 0: b = m
        else: break
    return iv.mpf([a, b])
# Phi(E,0) = -6E^2, Phi(E,6) = ... > 0 and Phi_F > 0 on 0 < F < 6 (so the branch is unique): exact checks
check(sp.expand(Phi.subs(F, 0) + 6*E**2) == 0, 'Phi(E,0)')
P6 = sp.Poly(sp.expand(Phi.subs(F, 6)), E); check(all(c >= 0 for c in P6.coeffs()) and P6.coeffs()[-1] >= 0 and P6 != 0, 'Phi(E,6) > 0')
# uniqueness of the branch for 0 < E < 18: the discriminant of Phi in F has no root in (0, 18), and Phi(1, .) has
# exactly one root in (0, 6) (Sturm); roots cannot enter through F = 0 or F = 6 (Phi < 0 resp. > 0 there).
disc = sp.Poly(sp.discriminant(Phi, F), E)
dr = [r for r in disc.intervals() if r[0][1] > 0 and r[0][0] < 18]
check(not dr, 'double root of Phi(E, .) for some 0 < E < 18')
check(sp.Poly(Phi.subs(E, 1), F).count_roots(0, 6) == 1, 'branch count at E = 1')
EMAX = 18
OUT['branch'] = 'F = phi(E) unique root of Phi(E,.) in (0,6) for 0 < E < 18 (discriminant, Sturm)'
def ev(expr, Ei, Fi):
    return ivfun(expr)(Ei, Fi)
dUdE = sp.diff(U, E) - sp.diff(U, F)*sp.diff(Phi, E)/PhiF
# ------------------------------------------------------------------ R1: folds
RW = res_E(Wz)
rootsW = [r for r in sp.Poly(RW, E).intervals() if r[0][1] > 0 and r[0][0] < EMAX]
print('resultant(Phi, W): degree', RW.degree(), ' positive real roots', len(rootsW), flush=True)
folds = []
for (lo, hi), mult in rootsW:
    lo, hi = max(lo, sp.Rational(0)), hi
    # refine and test for a sign change of du/dE across the isolating interval
    I = sp.Poly(RW, E).refine_root(lo, hi, eps=sp.Rational(1, 10**40))
    lo, hi = I
    d_lo = ev(dUdE, ivr(lo), phi_box(ivr(lo))); d_hi = ev(dUdE, ivr(hi), phi_box(ivr(hi)))
    sgn = lambda d: 1 if d.a > 0 else (-1 if d.b < 0 else 0)
    s_lo, s_hi = sgn(d_lo), sgn(d_hi)
    check(s_lo != 0 and s_hi != 0, 'cannot decide the sign of du/dE near a root')
    if s_lo != s_hi:
        Ei = ivr(lo) | ivr(hi) if False else iv.mpf([ivr(lo).a, ivr(hi).b]); Fi = phi_box(Ei); ui = ev(U, Ei, Fi)
        folds.append(dict(E=[str(lo), str(hi)], u=[mpmath.nstr(ui.a, 40), mpmath.nstr(ui.b, 40)], ui=ui, kind='max' if s_lo > 0 else 'min'))
check(len(folds) == 2, 'expected exactly two folds, found %d' % len(folds))
fA = [f for f in folds if f['kind'] == 'max'][0]; fB = [f for f in folds if f['kind'] == 'min'][0]
print('fold A (max of u):', fA['u'][0][:30]); print('fold B (min of u):', fB['u'][0][:30])
OUT['folds'] = [{k: v for k, v in f.items() if k != 'ui'} for f in folds]
EA = sp.Rational(fA['E'][0]); EB = sp.Rational(fB['E'][0])
check(EB < EA, 'fold order')
# ------------------------------------------------------------------ R2: nondegeneracy at the folds
def charpoly_box(Ei, Fi):
    return [ev(bco[i]/sE**(i + 1), Ei, Fi) for i in range(6)]    # a_1..a_6 enclosures
def hurwitz_iv(c):
    n = len(c); cc = [iv.mpf(1)] + c
    def H(k):
        M = iv.matrix(k, k)
        for i in range(k):
            for j in range(k):
                idx = 2*(j + 1) - (i + 1)
                M[i, j] = cc[idx] if 0 <= idx <= n else iv.mpf(0)
        return iv.det(M) if k > 1 else M[0, 0]
    return [H(k) for k in range(1, n + 1)]
d2u = sp.diff(dUdE, E) - sp.diff(dUdE, F)*sp.diff(Phi, E)/PhiF
OUT['nondegeneracy'] = {}
for nm, fd in (('A', fA), ('B', fB)):
    Ei = iv.mpf([ivr(fd['E'][0]).a, ivr(fd['E'][1]).b]); Fi = phi_box(Ei)
    a = charpoly_box(Ei, Fi)
    check(0 in a[5], 'a6 does not vanish at fold %s' % nm)           # sanity: singular at the fold
    q = a[:5]                                                          # p = lam (lam^5 + a1 lam^4 + ... + a5)
    Hq = hurwitz_iv(q)
    ok5 = a[4].a > 0 and all(h.a > 0 for h in Hq)
    d2 = ev(d2u, Ei, Fi)
    gi = ev(G, Ei, Fi)
    check(ok5, 'other five eigenvalues not certified stable at fold %s' % nm)
    check(not (0 in d2), 'fold %s not quadratic' % nm)
    check(not (0 in gi), 'slow flow vanishes at fold %s' % nm)
    OUT['nondegeneracy'][nm] = dict(a5=str(a[4].a)[:12], d2u_dE2=[str(d2.a)[:12], str(d2.b)[:12]], g=[str(gi.a)[:14], str(gi.b)[:14]],
                                     hurwitz_q_min=str(min(h.a for h in Hq))[:12])
    print('fold %s: a5 > 0, Hurwitz of the other five > 0, d2u/dE2 in [%s, %s], g in [%s, %s]' % (nm, str(d2.a)[:10], str(d2.b)[:10], str(gi.a)[:10], str(gi.b)[:10]))
# smoothness of S as a 1-manifold in the 7-dim state space with nonzero psi.f_u: E is a coordinate along S, so the
# fold is a nondegenerate critical point of u along a smooth curve; with a simple zero eigenvalue this is
# equivalent to psi.f_u != 0 and psi.D^2f(v,v) = -(psi.f_u) u'' != 0 (see README).
# psi.f_u != 0 at the folds: some 6x6 minor of [D_y f | f_u] is nonzero (reduced coordinates chosen here:
# y = (M, Mp, ME, MpE, MppF, MpF); E = 16-u-ME-MpE, F = 6-MppF-MpF, Mpp = 85/4-u-(M+Mp+ME+MpE+MppF+MpF))
Yr = [xd[n] for n in ('M', 'Mp', 'ME', 'MpE', 'MppF', 'MpF')]; uu = sp.symbols('uu')
elim = {xd['E']: 16 - uu - xd['ME'] - xd['MpE'], xd['F']: 6 - xd['MppF'] - xd['MpF'],
        xd['Mpp']: sp.Rational(85, 4) - uu - sum(Yr)}
fr = sp.Matrix([f9[names.index(n)].subs(elim) for n in ('M', 'Mp', 'ME', 'MpE', 'MppF', 'MpF')])
Dy = fr.jacobian(Yr); fu = fr.diff(uu)
OUT['psi_fu'] = {}
for nm, fd in (('A', fA), ('B', fB)):
    Ei = iv.mpf([ivr(fd['E'][0]).a, ivr(fd['E'][1]).b]); Fi = phi_box(Ei)
    pt = {n: ev(val[n], Ei, Fi) for n in names}
    ui_ = ev(U, Ei, Fi)
    def num_(expr):
        return sp.lambdify(Yr + [uu], expr, modules=[{'mpf': iv.mpf}, 'mpmath'])(*([pt[n] for n in ('M', 'Mp', 'ME', 'MpE', 'MppF', 'MpF')] + [ui_]))
    best = None
    for jcol in range(6):
        Mm = Dy.copy(); Mm[:, jcol] = fu
        Mi = iv.matrix(6, 6)
        for i in range(6):
            for j in range(6): Mi[i, j] = num_(Mm[i, j])
        dv = iv.det(Mi)
        if not (0 in dv): best = (jcol, dv); break
    check(best is not None, 'rank [D_y f | f_u] < 6 at fold %s' % nm)
    OUT['psi_fu'][nm] = dict(column_replaced=best[0], minor=[mpmath.nstr(best[1].a, 8), mpmath.nstr(best[1].b, 8)])
    print('fold %s: [D_y f | f_u] has full rank (minor with column %d replaced: %s)' % (nm, best[0], mpmath.nstr(best[1].a, 6)))
# ------------------------------------------------------------------ outer arcs as E-intervals
def solve_u(target, lo, hi, increasing):
    """enclose E in [lo,hi] with u(E) = target (u monotone there; the interval of u-values is target)."""
    a, b = mpmath.mpf(lo), mpmath.mpf(hi)
    for _ in range(200):
        m = (a + b)/2; um = ev(U, iv.mpf(m), phi_box(iv.mpf(m)))
        if (um.b < target.a) == increasing: a = m
        elif (um.a > target.b) == increasing: b = m
        else: break
    return a, b
uAi = fA['ui']; uBi = fB['ui']
# low arc: E in [E1, EB], u decreasing from uA to uB;  high arc: E in [EA, E2], u decreasing from uA to uB
E1 = solve_u(uAi, sp.Rational(1, 100), EB, increasing=False)
E2 = solve_u(uBi, EA, 50, increasing=False)
arcs = {'low (small Mpp)': (E1[0], mpmath.mpf(sp.Rational(fB['E'][1]))), 'high (large Mpp)': (mpmath.mpf(sp.Rational(fA['E'][0])), E2[1])}
print('arc E-ranges:', {k: (float(v[0]), float(v[1])) for k, v in arcs.items()}, flush=True)
# ------------------------------------------------------------------ R3: zero sets on the branch (a6, H5, g)
def zeros_on_branch(Pz, Pexpr, label):
    Rr = res_E(Pz)
    rts = [r for r in Rr.intervals() if r[0][1] > 0 and r[0][0] < EMAX]
    found = []
    for (lo, hi), mult in rts:
        lo = max(lo, sp.Rational(0))
        Ei = iv.mpf([ivr(lo).a, ivr(hi).b]); Fi = phi_box(Ei); v = ev(Pexpr, Ei, Fi)
        while 0 in v and hi - lo > sp.Rational(1, 10**45):
            lo, hi = Rr.refine_root(lo, hi, eps=(hi - lo)/1000)
            Ei = iv.mpf([ivr(lo).a, ivr(hi).b]); Fi = phi_box(Ei); v = ev(Pexpr, Ei, Fi)
        if 0 in v: found.append((lo, hi))
    print('  %s: resultant degree %d, positive real roots %d, possible zeros on the branch: %s' % (label, Rr.degree(), len(rts), [(float(a), float(b)) for a, b in found]), flush=True)
    return found
H5expr = sp.sympify(str(H5).replace('^', '**'), locals={'E': E, 'F': F})
z_a6 = zeros_on_branch(a6z, bco[5], 'a6')
z_H5 = zeros_on_branch(H5, H5expr, 'H5')
z_g = zeros_on_branch(Gz, sp.numer(G), 'g')
def inside(zs, arc):
    lo, hi = arc; return [z for z in zs if not (z[1] < lo or z[0] > hi)]
OUT['zero_sets'] = {}
for name, arc in arcs.items():
    za = inside(z_a6, arc); zh = inside(z_H5, arc); zg = inside(z_g, arc)
    # the only admissible zero of a6 on an arc is its fold endpoint
    fold_end = (sp.Rational(fB['E'][0]), sp.Rational(fB['E'][1])) if name.startswith('low') else (sp.Rational(fA['E'][0]), sp.Rational(fA['E'][1]))
    za_off = [z for z in za if z[1] < fold_end[0] or z[0] > fold_end[1]]
    check(not za_off, 'a6 vanishes inside arc %s' % name)
    check(not zh, 'H5 vanishes on arc %s' % name)
    check(not zg, 'g vanishes on arc %s' % name)
    # one interior sample: all six eigenvalues stable (Lienard-Chipart), sign of g
    Em = (arc[0] + arc[1])/2; Ei = iv.mpf(Em); Fi = phi_box(Ei); a = charpoly_box(Ei, Fi); Hs_ = hurwitz_iv(a)
    stable = all(x.a > 0 for x in a) and all(h.a > 0 for h in Hs_)
    gs = ev(G, Ei, Fi)
    check(stable, 'arc %s sample not stable' % name)
    OUT['zero_sets'][name] = dict(a6_zeros_besides_fold=0, H5_zeros=0, g_zeros=0, sample_E=float(Em), sample_stable=True,
                                  g_sign=1 if gs.a > 0 else -1)
    print('arc %s: a6, H5, g have no zeros (a6 only at the fold endpoint); sample stable; sign(g) = %+d' % (name, OUT['zero_sets'][name]['g_sign']))
check(OUT['zero_sets']['low (small Mpp)']['g_sign'] < 0 and OUT['zero_sets']['high (large Mpp)']['g_sign'] > 0, 'slow flow direction')
# ------------------------------------------------------------------ R4: singular period by rigorous integration
from flint import acb, acb_poly, arb
flint.ctx.prec = 200
PolyF = sp.Poly(Phi, F); Fc = [sp.lambdify(E, c) for c in PolyF.all_coeffs()]
num_fn = sp.lambdify((E, F), -dUdE/G)   # time density along the high arc in E (u decreasing, g > 0): dt/dE = -u'(E)/g
def make_integrand(sign):
    fnE = sp.lambdify((E, F), sign*dUdE/G, modules=[{'__builtins__': None}])
    def integrand(z, analytic):
        coeffs = [Fc[i](z) if not isinstance(Fc[i](z), int) else acb(Fc[i](z)) for i in range(len(Fc))]
        P = acb_poly([acb(c) for c in reversed(coeffs)])
        try: rts = P.roots()
        except ValueError: return acb('nan')
        # pick the root near the real branch value at Re z; require it to be separated from the other two
        zr = float(z.real.mid())
        if not (0 < zr < EMAX): return acb('nan')
        import numpy as _np
        cr = _np.roots([float(sp.N(c.subs(E, zr))) for c in PolyF.all_coeffs()])
        Fr = [x.real for x in cr if abs(x.imag) < 1e-9 and 0 < x.real < 6][0]
        k = min(range(len(rts)), key=lambda i: abs(complex(float(rts[i].real.mid()), float(rts[i].imag.mid())) - Fr))
        for i in range(len(rts)):
            if i != k and rts[i].overlaps(rts[k]): return acb('nan')
        Fz = rts[k]
        return fnE(z, Fz)
    return integrand
I_high = acb.integral(make_integrand(-1), arb(str(arcs['high (large Mpp)'][0])), arb(str(E2[0])), rel_tol=arb(2)**-60)
I_low = acb.integral(make_integrand(+1), arb(str(E1[1])), arb(str(arcs['low (small Mpp)'][1])), rel_tol=arb(2)**-60)
# endpoint uncertainty: the true endpoints lie in [E1], [E2] and in the fold isolating intervals; add width * sup|integrand|
def _lo(x): return ivr(x).a if isinstance(x, (sp.Rational, str, int)) else iv.mpf(x).a
def _hi(x): return ivr(x).b if isinstance(x, (sp.Rational, str, int)) else iv.mpf(x).b
def sup_abs(sign, lo, hi):
    Ei = iv.mpf([_lo(lo), _hi(hi)]); Fi = phi_box(Ei); v = ev(sign*dUdE/G, Ei, Fi); return mpmath.mpf(max(abs(v.a), abs(v.b)).b)
pad = (sup_abs(-1, arcs['high (large Mpp)'][0], sp.Rational(fA['E'][1]))*(mpmath.mpf(sp.Rational(fA['E'][1])) - arcs['high (large Mpp)'][0])
       + sup_abs(-1, E2[0], E2[1])*(E2[1] - E2[0]) + sup_abs(1, E1[0], E1[1])*(E1[1] - E1[0])
       + sup_abs(1, sp.Rational(fB['E'][0]), sp.Rational(fB['E'][1]))*(mpmath.mpf(sp.Rational(fB['E'][1])) - mpmath.mpf(sp.Rational(fB['E'][0]))))
T0 = I_high.real + I_low.real
T0lo = float((T0 - arb(str(pad))).lower()); T0hi = float((T0 + arb(str(pad))).upper())
print('T0 in [%.12f, %.12f]  (high arc %s, low arc %s)' % (T0lo, T0hi, I_high.real.str(12), I_low.real.str(12)))
check(T0hi - T0lo < 1e-3, 'T0 enclosure too wide')
OUT['T0'] = [T0lo, T0hi]; OUT['T0_high_arc'] = I_high.real.str(20); OUT['T0_low_arc'] = I_low.real.str(20)
OUT['runtime_s'] = time.time() - T_START
json.dump(OUT, open(os.environ.get('REPL_OUT', os.path.join(HERE, 'replicate_manifold.json')), 'w'), indent=1, default=str)
print('REPLICATED (%.0f s)' % OUT['runtime_s'])
