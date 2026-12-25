"""Generic (list-based) evaluation of the model in any number type supporting + - * :
arb, acb, mpf, mpc.  Same chart as design_model (eliminate M, MAPKK, MKP3, Z)."""
from fractions import Fraction
import design_model as R

NS, NR = R.NS, R.NR
Nl = [[int(R.N[i, r]) for r in range(NR)] for i in range(NS)]
El = [[int(R.E[i, j]) for j in range(9)] for i in range(NS)]
FREEI = [R.I[s] for s in R.FREE]
ELIMI = [R.I[s] for s in R.ELIM]
RE = [[R.I[s] for s in st[1]] for st in R.STEPS]
KNAME = [st[0] for st in R.STEPS]


import os
def kvec(kon_M, Kd, conv):
    """rate constants as exact rationals converted by conv (e.g. flint.arb / mp.mpf): every published constant is the
    exact decimal it is written as (0.02 = 1/50), kon = kon_M/10^9, koff = kon*Kd.  PROP38_CONSTS=binary instead takes
    the nearest double of every constant (kon = fl(kon_M/1e9), koff = fl(kon*Kd)), only to reproduce FINDING_PROP38."""
    if os.environ.get('PROP38_CONSTS') == 'binary':
        kd = float(kon_M) / 1e9
        kon, koff = Fraction(kd), Fraction(kd * float(Kd))
        p = {k: Fraction(float(v)) for k, v in R.PAR.items()}
    else:
        kon = Fraction(repr(float(kon_M))) / 10**9
        koff = kon * Fraction(repr(float(Kd)))
        p = {k: Fraction(repr(float(v))) for k, v in R.PAR.items()}
    p.update(kon=kon, koff=koff)
    return [conv(p[n].numerator) / conv(p[n].denominator) for n in KNAME]


def xof(y, D, tot, zero):
    T = list(tot) + [D]
    x = []
    for i in range(NS):
        v = zero
        for j in range(9):
            if El[i][j]: v = v + El[i][j] * y[j]
        if i in ELIMI: v = v + T[ELIMI.index(i)]
        x.append(v)
    return x


def H(k, x, zero):
    r = [k[q] * (x[RE[q][0]] * x[RE[q][1]] if len(RE[q]) == 2 else x[RE[q][0]]) for q in range(NR)]
    return [sum((Nl[i][q] * r[q] for q in range(NR) if Nl[i][q]), zero) for i in FREEI]


def Jx(k, x, zero, linear_only=False):
    """d rates/dx (NR x NS); linear_only: only the part linear in x (for dA/dD)."""
    G = [[zero] * NS for _ in range(NR)]
    for q in range(NR):
        if len(RE[q]) == 1:
            if not linear_only: G[q][RE[q][0]] = k[q]
        else:
            a, b = RE[q]
            G[q][a] = G[q][a] + k[q] * x[b]; G[q][b] = G[q][b] + k[q] * x[a]
    return G


def A(k, x, zero, linear_only=False):
    G = Jx(k, x, zero, linear_only)
    # PF N G E
    NG = [[sum((Nl[i][q] * G[q][c] for q in range(NR) if Nl[i][q]), zero) for c in range(NS)] for i in FREEI]
    return [[sum((NG[a][c] * El[c][j] for c in range(NS) if El[c][j]), zero) for j in range(9)] for a in range(9)]


def HD(k, x, zero):
    G = Jx(k, x, zero)
    z = R.I['Z']
    return [sum((Nl[i][q] * G[q][z] for q in range(NR) if Nl[i][q]), zero) for i in FREEI]


def B(k, u, v, zero):
    U = [sum((El[i][j] * u[j] for j in range(9) if El[i][j]), zero) for i in range(NS)]
    V = [sum((El[i][j] * v[j] for j in range(9) if El[i][j]), zero) for i in range(NS)]
    r = [zero] * NR
    for q in range(NR):
        if len(RE[q]) == 2:
            a, b = RE[q]
            r[q] = k[q] * (U[a] * V[b] + U[b] * V[a])
    return [sum((Nl[i][q] * r[q] for q in range(NR) if Nl[i][q]), zero) for i in FREEI]
