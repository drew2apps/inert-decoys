"""Folds, slow flow at folds, fold nondegeneracy, other eigenvalues at folds, singular period T0."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from relax_B import *
mp.mp.dps = 30
def Ebranch(q, Eguess):
    rts = Eroots(q)
    return min(rts, key=lambda e: abs(e - Eguess))
def p0_at(q, Eg):
    E = Ebranch(q, Eg); return info(q, E)['p0']
def fold(qa, qb, Eg):
    fa = p0_at(qa, Eg)
    for _ in range(80):
        qm = (qa + qb)/2; fm = p0_at(qm, Eg)
        if (fm > 0) == (fa > 0): qa, fa = qm, fm
        else: qb = qm
    q = (qa + qb)/2; E = Ebranch(q, Eg); return q, E
res = {}
# upper fold: between q=0.2116 (p0>0?) and 0.2150 (p0<0) on high-Mpp branch; lower fold between 0.1972 and 0.19275
for name, qa, qb, Eg in [('A_upper', mp.mpf('0.1594'), mp.mpf('0.21503'), mp.mpf('2.86')),
                         ('B_lower', mp.mpf('0.19724'), mp.mpf('0.13964'), mp.mpf('1.40'))]:
    q, E = fold(qa, qb, Eg)
    I = info(q, E); x = state(q, E)
    ev, pc = redp(J_of(x)); ev = sorted(ev, key=lambda z: abs(z))
    # nondegeneracy: u(q) along branch has nonzero second derivative wrt arclength; use q as parameter
    uq = lambda qq: u_of(qq, Ebranch(qq, E))
    d1 = mp.diff(uq, q, 1); d2 = mp.diff(uq, q, 2)
    res[name] = dict(q=q, E=E, u=I['u'], Mpp=x['Mpp'], g=I['g'], du_dq=d1, d2u_dq2=d2,
                     eigs=[mp.nstr(z, 6) for z in ev])
    print(name, 'q', mp.nstr(q, 12), 'E', mp.nstr(E, 12), 'u', mp.nstr(I['u'], 10), 'Mpp', mp.nstr(x['Mpp'], 6),
          'g', mp.nstr(I['g'], 6), "u'(q)", mp.nstr(d1, 3), "u''(q)", mp.nstr(d2, 6))
    print('   reduced eigenvalues at fold:', [mp.nstr(z, 5) for z in ev])
uA, uB = res['A_upper']['u'], res['B_lower']['u']
# find q on high branch where u=uB, and on low branch where u=uA
def solve_u(target, qlo, qhi, Eg):
    f = lambda qq: u_of(qq, Ebranch(qq, Eg)) - target
    a, b = qlo, qhi; fa = f(a)
    assert (fa > 0) != (f(b) > 0), (fa, f(b))
    for _ in range(90):
        mdl = (a + b)/2; fm = f(mdl)
        if (fm > 0) == (fa > 0): a, fa = mdl, fm
        else: b = mdl
    return (a + b)/2
qhB = solve_u(uB, mp.mpf('0.11285'), mp.mpf('0.1594'), mp.mpf('5'))
qlA = solve_u(uA, mp.mpf('0.13964'), mp.mpf('0.098855'), mp.mpf('0.9'))
print('high branch at u_B: q', mp.nstr(qhB, 10), ' low branch at u_A: q', mp.nstr(qlA, 10))
def integrand(qq, Eg):
    E = Ebranch(qq, Eg); I = info(qq, E)
    d = mp.diff(lambda s: u_of(s, Ebranch(s, E)), qq)
    return d / I['g']
# high branch: E continues from ~5 at qhB to fold E_A; guess via linear interpolation in q
EA, EB = res['A_upper']['E'], res['B_lower']['E']
qA, qB = res['A_upper']['q'], res['B_lower']['q']
E_hB = Ebranch(qhB, mp.mpf('5')); E_lA = Ebranch(qlA, mp.mpf('0.9'))
mp.mp.dps = 20
def guessH(qq): return E_hB + (EA - E_hB)*(qq - qhB)/(qA - qhB)
def guessL(qq): return EB + (E_lA - EB)*(qq - qB)/(qlA - qB)
TH = mp.quad(lambda qq: integrand(qq, guessH(qq)), [qhB, (qhB+qA)/2, qA])
TL = mp.quad(lambda qq: integrand(qq, guessL(qq)), [qB, (qB+qlA)/2, qlA])
print('T_high', mp.nstr(TH, 8), ' T_low', mp.nstr(TL, 8), ' T0', mp.nstr(abs(TH) + abs(TL), 8))
# Mpp at landing points (jump targets in the singular limit): low branch at u_A, high branch at u_B
print('landing Mpp: low branch at uA', mp.nstr(state(qlA, E_lA)['Mpp'], 6), ' high branch at uB', mp.nstr(state(qhB, E_hB)['Mpp'], 6))
