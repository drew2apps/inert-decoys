"""check `markevich-no-hopf`: exact (rational-arithmetic) classification of a positive steady state of BIOMD0000000026.
Input: rational free (M, MAPKK, MKP3) and rational constants; builds x exactly, the class Jacobian exactly
(fmpq_mat), its char. polynomial, Hurwitz determinants; RHP count by Routh-Hurwitz sign changes, number of positive
real roots by certified complex root isolation (arb). osc := RHP count 2 and no real root in Re>0."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import flint
from rmodel import SP, RX, KNAMES, Y, N, ELIM, KEEP, C

def q(r): r = Fr(r); return flint.fmpq(r.numerator, r.denominator)

def x_exact(M, E, F, d):
    d = {k: Fr(v) for k, v in d.items()}; M, E, F = Fr(M), Fr(E), Fr(F)
    ME = d['k1'] * M * E / (d['k_1'] + d['k2']); MpF = d['k2'] * ME / d['h5']
    Mp = MpF * (d['h_4'] + d['h5']) / (d['h4'] * F); MpE = d['k3'] * Mp * E / (d['k_3'] + d['k4'])
    MppF = d['k4'] * MpE / d['h2']; Mpp = MppF * (d['h_1'] + d['h2']) / (d['h1'] * F)
    Xd = (d['h2'] * MppF + d['h_3'] * Mp * F) / d['h3']; MF = (d['h5'] * MpF + d['h_6'] * M * F) / d['h6']
    v = dict(M=M, Mp=Mp, Mpp=Mpp, MAPKK=E, MKP3=F, M_MAPKK=ME, Mp_MAPKK=MpE, Mpp_MKP3=MppF,
             Mp_MKP3_dep=Xd, Mp_MKP3=MpF, M_MKP3=MF)
    return [v[s] for s in SP]

def classify(M, E, F, d):
    x = x_exact(M, E, F, d); k = [Fr(d[n]) for n in KNAMES]; n = len(SP)
    # steady-state residual must be exactly zero
    for i in range(n):
        acc = Fr(0)
        for j in range(len(RX)):
            if N[i, j]:
                r = k[j]
                for s in range(n):
                    if Y[j, s]: r *= x[s]
                acc += int(N[i, j]) * r
        assert acc == 0
    Jf = [[Fr(0)] * n for _ in range(n)]
    for j in range(len(RX)):
        reac = [s for s in range(n) if Y[j, s]]
        for s in reac:
            dv = k[j]
            for o in reac:
                if o != s: dv *= x[o]
            for i in range(n):
                if N[i, j]: Jf[i][s] += int(N[i, j]) * dv
    A = [[Jf[a][b] - sum(Jf[a][ELIM[c]] * int(C[c, kb]) for c in range(3)) for kb, b in enumerate(KEEP)] for a in KEEP]
    nn = len(A)
    Am = flint.fmpq_mat(nn, nn, [q(v) for row in A for v in row])
    cp = Am.charpoly()                     # monic, det(lambda I - A)
    co = [cp[nn - i] for i in range(nn + 1)]   # a0..an
    H = []
    for kk in range(1, nn + 1):
        Hm = flint.fmpq_mat(kk, kk, [(co[2 * (j + 1) - (i + 1)] if 0 <= 2 * (j + 1) - (i + 1) <= nn else 0)
                                       for i in range(kk) for j in range(kk)])
        H.append(Hm.det())
    if any(h == 0 for h in H): return dict(degenerate=True, H=H)
    seq = [flint.fmpq(1), H[0]] + [H[i] / H[i - 1] for i in range(1, nn)]
    nrhp = sum(1 for a, b in zip(seq, seq[1:]) if (a > 0) != (b > 0))
    if nrhp != 2:
        return dict(degenerate=False, nrhp=nrhp, npos_real=None, osc=False, det_negJ=co[nn],
                    H_signs=[int(h > 0) - int(h < 0) for h in H])
    # positive real roots: exact Sturm count (sympy) on (0, inf)
    import sympy
    lam = sympy.Symbol('l')
    P = sympy.Poly([sympy.Rational(int(c.p), int(c.q)) for c in co], lam, domain='QQ')
    npos = int(P.count_roots(0, None)) - (1 if P.eval(0) == 0 else 0)
    return dict(degenerate=False, nrhp=nrhp, npos_real=npos, osc=(nrhp == 2 and npos == 0),
                det_negJ=co[nn], H_signs=[int(h > 0) - int(h < 0) for h in H])
