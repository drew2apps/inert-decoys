"""Float (numpy/mpmath) version of my independent model, for scans, optimisation, spectra and simulation."""
import sys; sys.path.insert(0, __file__.rpartition("/")[0] or ".")
import numpy as np, mymodel as MM

SP = MM.SPECIES; NS = MM.NS; IX = MM.IX
K = {n: float(v) for n, v in MM.K.items()}
Nmat = np.array(MM.Nmat.tolist(), float)
Yal = np.zeros((MM.NR, NS))
for j, (al, nu, k) in enumerate(MM.RX):
    for i, c in al.items():
        Yal[j, i] = c
Kvec = np.array([float(k) for _, _, k in MM.RX])
LAW = MM.LAW


def ss(M, E, F):
    k = K
    ME = k['k1'] * M * E / (k['k_1'] + k['k2'])
    MpF = k['k2'] * ME / k['h5']
    Mp = MpF * (k['h_4'] + k['h5']) / (k['h4'] * F)
    MpE = k['k3'] * Mp * E / (k['k_3'] + k['k4'])
    MppF = k['k4'] * MpE / k['h2']
    Mpp = MppF * (k['h_1'] + k['h2']) / (k['h1'] * F)
    dep = (k['h2'] * MppF + k['h_3'] * Mp * F) / k['h3']
    MF = (k['h5'] * MpF + k['h_6'] * M * F) / k['h6']
    v = dict(M=M, Mp=Mp, Mpp=Mpp, MAPKK=E, MKP3=F, M_MAPKK=ME, Mp_MAPKK=MpE,
             Mpp_MKP3=MppF, Mp_MKP3_dep=dep, Mp_MKP3=MpF, M_MKP3=MF)
    return np.array([v[s] for s in SP])


def totals(x):
    return {n: float(sum(x[IX[s]] for s in l)) for n, l in LAW.items()}


def rhs(x, Nm=None, Ya=None, kv=None):
    Nm = Nmat if Nm is None else Nm; Ya = Yal if Ya is None else Ya; kv = Kvec if kv is None else kv
    return Nm @ (kv * np.prod(np.maximum(x, 0)[None, :] ** Ya, 1))


def jac(x, Nm=None, Ya=None, kv=None):
    Nm = Nmat if Nm is None else Nm; Ya = Yal if Ya is None else Ya; kv = Kvec if kv is None else kv
    n = len(x); J = np.zeros((n, n))
    for j in range(len(kv)):
        rs = np.where(Ya[j] > 0)[0]
        for s in rs:
            v = kv[j] * Ya[j, s] * np.prod([x[o] ** (Ya[j, o] - (o == s)) for o in rs])
            J[:, s] += Nm[:, j] * v
    return J


def phi(J, X, w):
    """Phi(iw) = P(iw) / (iw R_X(iw)) by determinants (floats)"""
    n = J.shape[0]; i = IX[X]; z = 1j * w
    P = np.linalg.det(z * np.eye(n) - J)
    keep = [a for a in range(n) if a != i]
    R = np.linalg.det(z * np.eye(n - 1) - J[np.ix_(keep, keep)])
    return P / (z * R)


def binder(ph, w):
    if not (ph.real < 0 and ph.imag > 0):
        return None
    beta = w * (-ph.real) / ph.imag
    alpha = ph.imag * (beta ** 2 + w ** 2) / w
    return alpha, beta


def ext(X, kon, koff):
    """extended network with Z, XZ appended"""
    sp2 = SP + ['Z', 'XZ']
    n = NS + 2
    Nm = np.zeros((n, MM.NR + 2)); Ya = np.zeros((MM.NR + 2, n))
    Nm[:NS, :MM.NR] = Nmat; Ya[:MM.NR, :NS] = Yal
    kv = np.concatenate([Kvec, [kon, koff]])
    iX, iZ, iW = IX[X], NS, NS + 1
    j = MM.NR
    Nm[iX, j] = -1; Nm[iZ, j] = -1; Nm[iW, j] = 1; Ya[j, iX] = 1; Ya[j, iZ] = 1
    j += 1
    Nm[iX, j] = 1; Nm[iZ, j] = 1; Nm[iW, j] = -1; Ya[j, iW] = 1
    return sp2, Nm, Ya, kv


def decoy_totals(x, X, alpha, kon, koff):
    """pools including the decoy-bound target: XZ = alpha*x_X/koff, z = alpha/kon"""
    xX = x[IX[X]]
    XZ = alpha * xX / koff
    z = alpha / kon
    T = totals(x)
    for n, l in LAW.items():
        if X in l:
            T[n] = T[n] + XZ
    return T, z, XZ
