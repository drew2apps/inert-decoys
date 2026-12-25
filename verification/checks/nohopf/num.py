"""Independent cross-check of the chart polynomials (port of the earlier random-state check): random positive DFC_R
steady states (and states on faces with irreversible binding) from concentrations and rate constants in exact
rationals; ODE residual 0; Vassena's symbols p; chart coordinates recovered; c0..c6 of the exact sympy Berkowitz
characteristic polynomial of the numeric Jacobian equal the chart polynomials; T, Delta2..Delta4, B2+ > 0."""
import random
from fractions import Fraction as F
import sympy as sp


def run(N, nn, ctx, cs, P5, P6, seed=8):
    random.seed(seed)
    def rr(): return F(random.randint(1, 10**3), random.randint(1, 10**3)) * F(10) ** random.randint(-3, 3)
    lam = sp.Symbol('lam'); bad = 0; nstab = 0; nc6 = 0; minratio = None
    def rr(): return F(random.randint(1, 10**3), random.randint(1, 10**3)) * F(10) ** random.randint(-3, 3)
    lam = sp.Symbol('lam'); bad = 0; nstab = 0; nc6 = 0; minratio = None
    for it in range(N):
        A, B, C, E, Fc, U, V = (rr() for _ in range(7))
        k = {i: rr() for i in (2, 3, 5, 6, 8, 9, 11, 12)}
        if it % 3 == 0:  # some states on faces with irreversible binding
            for i in random.sample([2, 5, 8, 11], random.randint(1, 4)): k[i] = F(0)
        Y = k[3]*U/k[12]; X = k[6]*V/k[9]
        k[1] = (k[2]+k[3])*U/(A*E); k[4] = (k[5]+k[6])*V/(B*E); k[7] = (k[8]+k[9])*X/(C*Fc); k[10] = (k[11]+k[12])*Y/(B*Fc)
        rates = [k[1]*A*E, k[2]*U, k[3]*U, k[4]*B*E, k[5]*V, k[6]*V, k[7]*C*Fc, k[8]*X, k[9]*X, k[10]*B*Fc, k[11]*Y, k[12]*Y]
        # species A B C E F U V X Y; reactions as in nhr_core RX
        St = {'A': [-1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1], 'B': [0, 0, 1, -1, 1, 0, 0, 0, 1, -1, 1, 0],
              'C': [0, 0, 0, 0, 0, 1, -1, 1, 0, 0, 0, 0], 'E': [-1, 1, 1, -1, 1, 1, 0, 0, 0, 0, 0, 0],
              'F': [0, 0, 0, 0, 0, 0, -1, 1, 1, -1, 1, 1], 'U': [1, -1, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0],
              'V': [0, 0, 0, 1, -1, -1, 0, 0, 0, 0, 0, 0], 'X': [0, 0, 0, 0, 0, 0, 1, -1, -1, 0, 0, 0],
              'Y': [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, -1, -1]}
        if any(sum(s*v for s, v in zip(row, rates)) != 0 for row in St.values()): bad += 1; print('residual != 0'); continue
        p = dict(a=k[1]*E, e1=k[1]*A, u2=k[2], u3=k[3], b4=k[4]*E, e4=k[4]*B, v5=k[5], v6=k[6], c=k[7]*Fc, f7=k[7]*C,
                 x8=k[8], x9=k[9], b10=k[10]*Fc, f10=k[10]*B, y11=k[11], y12=k[12])
        R = [p['u2']/p['u3'], p['v5']/p['v6'], p['x8']/p['x9'], p['y11']/p['y12']]
        s = p['e1']/(p['b10']*(1+R[0])); r = p['f10']/(p['b10']*(1+R[1]))
        if p['e4'] != p['b4']*(1+R[3])*s or p['f7'] != p['b4']*(1+R[2])*r: bad += 1; print('parametrization mismatch'); continue
        pt = dict(a=p['a'], b4=p['b4'], b10=p['b10'], c=p['c'], s=s, r=r, u3=p['u3'], v6=p['v6'], x9=p['x9'], y12=p['y12'],
                  R1=R[0], R2=R[1], R3=R[2], R4=R[3])
        vals = [pt[v] for v in nn]
        def ev(P):   # exact rational evaluation of an fmpz_mpoly
            tot = F(0)
            for m, cf in zip(P.monoms(), P.coeffs()):
                t = F(int(cf))
                for v, e in zip(vals, m):
                    if e: t *= v**int(e)
                tot += t
            return tot
        cv = [ev(P) for P in cs]
        # independent: exact Jacobian char poly with sympy from rate constants and concentrations
        conc = dict(A=A, B=B, C=C, E=E, F=Fc, U=U, V=V, X=X, Y=Y); sl = list(conc)
        reac = [{'A': 1, 'E': 1}, {'U': 1}, {'U': 1}, {'B': 1, 'E': 1}, {'V': 1}, {'V': 1}, {'C': 1, 'F': 1}, {'X': 1}, {'X': 1},
                {'B': 1, 'F': 1}, {'Y': 1}, {'Y': 1}]
        Jm = sp.zeros(9, 9)
        for j, re_ in enumerate(reac):
            for sj in re_:   # d rate_j / d x_sj = rate_j / x_sj (all exponents 1)
                dr = rates[j] / conc[sj]
                for si in sl: Jm[sl.index(si), sl.index(sj)] += St[si][j] * sp.Rational(dr.numerator, dr.denominator)
        cp = sp.Poly((lam*sp.eye(9) - Jm).det(method='berkowitz'), lam).all_coeffs()
        cref = [F(int(sp.fraction(x)[0]), int(sp.fraction(x)[1])) for x in cp[:7]]
        if cref != cv or any(x != 0 for x in cp[7:]): bad += 1; print('char poly mismatch', it); continue
        c0, c1, c2, c3, c4, c5, c6 = cv
        p5, p6 = ev(P5), ev(P6); n5 = p5 - c5
        D2 = c1*c2 - c3; D3 = c3*D2 - c1**2*c4 + c1*c5
        D4 = c4*(D3 - c1*c5) - c5*(c2*D2 - 2*c1*c4) - c5**2 + c1*c6*D2
        B1 = c3*D3 - c1*c5*D2 + c1**3*c6
        B2 = p5*(c2*D2 - 2*c1*c4 + p5 + c5) - c1*p6*(c1*c2 - 2*c3)
        T = p5*D4 - p6*B1 - n5*B2; D5 = c5*D4 - c6*B1
        if not (T > 0 and D2 > 0 and D3 > 0 and D4 > 0 and B2 > 0): bad += 1; print('positivity fails', it); continue
        if c6 > 0:
            nc6 += 1
            if D5 > 0: nstab += 1
            else: bad += 1; print('c6>0 but D5<=0', it)
        q = T/(p5*D4); minratio = q if minratio is None or q < minratio else minratio
    return bad, nc6, nstab, minratio
    #print(f'{N} states: mismatches/failures {bad}; c6 > 0 at {nc6}, all with Delta5 > 0: {nstab == nc6}; min T/(P5 Delta4) = {float(minratio):.4g}')
    
    