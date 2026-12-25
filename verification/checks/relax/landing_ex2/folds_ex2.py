"""Certified fold balls for the second example (decoy on MpF, core totals (25,8,15)) in the chart (q,F) = ([Mp],[F]):
2D Krawczyk on  P(q,F) = 0 (steady state on the clamp line)  and  Crit(q,F) = U_q P_F - U_F P_q = 0  (critical point
of u = 15 - F - MppF - MpF along the curve).  Initial points from study/reduce_check.json.
Writes study/cert_folds.json with q, F, u balls (arb strings)."""
import json, os, sympy as sp, mpmath as mp
from flint import arb, arb_mat, ctx
ctx.prec = 256; mp.mp.dps = 70
HERE = os.path.dirname(os.path.abspath(__file__))
q, F, E = sp.symbols('q F E', positive=True)
k = [2,1,1,sp.Rational(1,4),sp.Rational(1,2),sp.Rational(1,8),16,4]
Ee = (8 - 16*q*F)/(1 + 4*q)                       # kinase law: E + ME + MpE = 8
a = k[6]*q*F; b = k[2]*q*Ee
st = dict(M=a/(k[0]*Ee), Mp=q, Mpp=b/(k[4]*F), ME=a/k[1], MpE=b/k[3], MppF=b/k[5], MpF=a/k[7])
sub = sum(st[s] for s in ['M','Mp','Mpp','ME','MpE','MppF','MpF']); pho = F + st['MppF'] + st['MpF']
P = sp.numer(sp.together(sub - pho - 10))
U = 15 - pho
Crit = sp.numer(sp.together(sp.diff(U, q)*sp.diff(P, F) - sp.diff(U, F)*sp.diff(P, q)))
Fs = [P, Crit]; Jm = sp.Matrix(Fs).jacobian([q, F])
fP = sp.lambdify((q, F), Fs, 'mpmath'); fJ = sp.lambdify((q, F), Jm, 'mpmath')
rc = json.load(open(os.path.join(HERE, 'study', 'reduce_check.json')))[1]
def arbify(e, qa, Fa):
    return eval(str(e), {'q': qa, 'F': Fa})
out = []
for key in ('fold1', 'fold2'):
    xi = mp.mpf(rc[key]['xi'])
    # q from the cubic at xi, F = xi/(4q)
    xs = sp.Symbol('xi', positive=True)
    C = sp.sympify(rc['cubic_in_q'], locals={'q': q, 'xi': xs}).subs(xs, sp.Float(rc[key]['xi'], 40))
    qq = [r for r in sp.Poly(C, q).nroots(n=40, maxsteps=500) if r.is_real and r > 0][0]
    z = mp.matrix([mp.mpf(str(qq)), xi/(4*mp.mpf(str(qq)))])
    for _ in range(60):
        dz = mp.lu_solve(mp.matrix(fJ(*z)), mp.matrix(fP(*z))); z -= dz
        if mp.norm(dz) < mp.mpf(10)**-60: break
    # Krawczyk
    m = [arb(mp.nstr(t, 65)) for t in z]
    Jmid = mp.matrix(fJ(*z)); Cm = Jmid**-1
    Ca = arb_mat([[arb(mp.nstr(Cm[i, j], 40)) for j in range(2)] for i in range(2)])
    r = arb('1e-40')
    X = [t + arb(0, r) for t in m]
    fm = [arbify(e, m[0], m[1]) for e in Fs]
    JX = [[arbify(Jm[i, j], X[0], X[1]) for j in range(2)] for i in range(2)]
    K = []
    for i in range(2):
        s = m[i] - sum((Ca[i, j]*fm[j] for j in range(2)), arb(0))
        for j in range(2):
            cij = (1 if i == j else 0) - sum((Ca[i, l]*JX[l][j] for l in range(2)), arb(0))
            s += cij*(X[j] - m[j])
        K.append(s)
    ok = all(K[i].lower() > X[i].lower() and K[i].upper() < X[i].upper() for i in range(2))
    assert ok, 'Krawczyk failed for ' + key
    qb, Fb = K
    Eb = arbify(Ee, qb, Fb); ub = arbify(U, qb, Fb)
    out.append(dict(name=key, q=qb.str(45, radius=True), F=Fb.str(45, radius=True), E=Eb.str(30), u=ub.str(30),
                    xi=(4*qb*Fb).str(30)))
    print(key, 'certified: u =', ub.str(25), ' xi =', (4*qb*Fb).str(20))
json.dump(dict(folds=out), open(os.path.join(HERE, 'study', 'cert_folds.json'), 'w'), indent=1)
