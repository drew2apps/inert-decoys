"""Model of BIOMD0000000026 + inert binder X + Z <-> XZ (written from the SBML reaction list).
Chart: eliminate M (ERK law), MAPKK (MEK law), MKP3 (MKP law), Z (binder law); the 9 free
coordinates are y = [Mp, Mpp, M_MAPKK, Mp_MAPKK, Mpp_MKP3, Mp_MKP3_dep, Mp_MKP3, M_MKP3, XZ].
Units nM, s.  kon given in M^-1 s^-1, Kd in nM, koff = kon*1e-9*Kd.
"""
import numpy as np

SP = ['M', 'Mp', 'Mpp', 'MAPKK', 'MKP3', 'M_MAPKK', 'Mp_MAPKK', 'Mpp_MKP3',
      'Mp_MKP3_dep', 'Mp_MKP3', 'M_MKP3', 'Z', 'XZ']
I = {s: i for i, s in enumerate(SP)}
PAR = dict(k1=0.02, k_1=1, k2=0.01, k3=0.032, k_3=1, k4=15, h1=0.045, h_1=1, h2=0.092,
           h3=1, h_3=0.01, h4=0.01, h_4=1, h5=0.5, h6=0.086, h_6=0.0011)
# irreversible elementary steps: (rate-constant name, reactants, products)
STEPS = [('k1', ['M', 'MAPKK'], ['M_MAPKK']), ('k_1', ['M_MAPKK'], ['M', 'MAPKK']),
         ('k2', ['M_MAPKK'], ['Mp', 'MAPKK']),
         ('k3', ['Mp', 'MAPKK'], ['Mp_MAPKK']), ('k_3', ['Mp_MAPKK'], ['Mp', 'MAPKK']),
         ('k4', ['Mp_MAPKK'], ['Mpp', 'MAPKK']),
         ('h1', ['Mpp', 'MKP3'], ['Mpp_MKP3']), ('h_1', ['Mpp_MKP3'], ['Mpp', 'MKP3']),
         ('h2', ['Mpp_MKP3'], ['Mp_MKP3_dep']),
         ('h3', ['Mp_MKP3_dep'], ['Mp', 'MKP3']), ('h_3', ['Mp', 'MKP3'], ['Mp_MKP3_dep']),
         ('h4', ['Mp', 'MKP3'], ['Mp_MKP3']), ('h_4', ['Mp_MKP3'], ['Mp', 'MKP3']),
         ('h5', ['Mp_MKP3'], ['M_MKP3']),
         ('h6', ['M_MKP3'], ['M', 'MKP3']), ('h_6', ['M', 'MKP3'], ['M_MKP3']),
         ('kon', ['Mp_MAPKK', 'Z'], ['XZ']), ('koff', ['XZ'], ['Mp_MAPKK', 'Z'])]
ELIM = ['M', 'MAPKK', 'MKP3', 'Z']
FREE = [s for s in SP if s not in ELIM]
ERK = ['M', 'Mp', 'Mpp', 'M_MAPKK', 'Mp_MAPKK', 'Mpp_MKP3', 'Mp_MKP3_dep', 'Mp_MKP3', 'M_MKP3', 'XZ']
MEK = ['MAPKK', 'M_MAPKK', 'Mp_MAPKK', 'XZ']
MKP = ['MKP3', 'Mpp_MKP3', 'Mp_MKP3_dep', 'Mp_MKP3', 'M_MKP3']
DEC = ['Z', 'XZ']
TOT = (6928.0, 5416.0, 1338.0)

NS, NR = len(SP), len(STEPS)
N = np.zeros((NS, NR))
for r, (kn, re, pr) in enumerate(STEPS):
    for s in re: N[I[s], r] -= 1
    for s in pr: N[I[s], r] += 1
W = np.zeros((4, NS))
for row, law in enumerate([ERK, MEK, MKP, DEC]):
    for s in law: W[row, I[s]] = 1
assert np.allclose(W @ N, 0)
# affine chart x = E y + e0(T); eliminated species carry coefficient 1 in exactly one law each
E = np.zeros((NS, 9))
for j, s in enumerate(FREE):
    E[I[s], j] = 1
    for row, law in enumerate([ERK, MEK, MKP, DEC]):
        if s in law: E[I[ELIM[row]], j] = -1
PF = np.zeros((9, NS))
for j, s in enumerate(FREE): PF[j, I[s]] = 1
eZ = np.zeros(NS); eZ[I['Z']] = 1     # dx/dD


class Model:
    def __init__(self, kon_M, Kd, tot=TOT, dtype=float):
        self.kon = kon_M * 1e-9
        self.koff = self.kon * Kd
        p = dict(PAR, kon=self.kon, koff=self.koff)
        self.k = np.array([p[s[0]] for s in STEPS])
        self.tot = tot
        self.re = [[I[s] for s in st[1]] for st in STEPS]

    def x(self, y, D):
        T = np.array([*self.tot, D])
        x = E @ y
        x[[I[s] for s in ELIM]] += T
        return x

    def rates(self, x):
        return np.array([self.k[r] * np.prod(x[self.re[r]]) for r in range(NR)])

    def dv(self, x):
        G = np.zeros((NR, NS))
        for r, ids in enumerate(self.re):
            if len(ids) == 1:
                G[r, ids[0]] = self.k[r]
            else:
                a, b = ids
                G[r, a] += self.k[r] * x[b]; G[r, b] += self.k[r] * x[a]
        return G

    def H(self, y, D):
        return PF @ N @ self.rates(self.x(y, D))

    def A(self, y, D):
        return PF @ N @ self.dv(self.x(y, D)) @ E

    def HD(self, y, D):
        return PF @ N @ self.dv(self.x(y, D)) @ eZ

    def B(self, u, v):
        """second derivative of y-field, u,v in y-space (complex ok)."""
        U, V = E @ u, E @ v
        out = np.zeros(NR, dtype=np.result_type(U, V))
        for r, ids in enumerate(self.re):
            if len(ids) == 2:
                a, b = ids
                out[r] = self.k[r] * (U[a] * V[b] + U[b] * V[a])
        return PF @ N @ out


def y_of_x(x):
    return np.array([x[I[s]] for s in FREE])
