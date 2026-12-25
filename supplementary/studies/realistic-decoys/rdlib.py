"""Realistic-decoy study for the Markevich-Hoek-Kholodenko ERK2/MEK1/MKP3 model (BIOMD0000000026).
Units: nM, s. Core network and steady-state chart from results/markevich-no-hopf/rmodel.py (independent SBML parse).
Decoy: X + Z <-> XZ (kon [nM^-1 s^-1], koff [s^-1]), Z a new conserved species."""
import os, sys, numpy as np
H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(H, '..', '..', 'results', 'markevich-no-hopf'))
import rmodel as R
SP, RX, PAR, N, Y, K0 = R.SP, R.RX, R.PAR, R.N, R.Y, R.K0
NS = len(SP); IX = {s: i for i, s in enumerate(SP)}
LAWS = R.LAW
def ss(M, E, F, d=PAR): return R.ss(M, E, F, d)
def totals(x):
    return {k: sum(x[IX[s]] for s in v) for k, v in LAWS.items()}

def ext_network(X, kon, koff):
    """extended (species list, reactions) with Z, XZ appended"""
    sp = SP + ['Z', 'XZ']
    rx = [(list(a), list(b), k) for a, b, k in RX] + [([X, 'Z'], ['XZ'], kon), (['XZ'], [X, 'Z'], koff)]
    n = len(sp); ix = {s: i for i, s in enumerate(sp)}
    Nm = np.zeros((n, len(rx))); Ym = np.zeros((len(rx), n)); k = np.zeros(len(rx))
    for j, (a, b, kk) in enumerate(rx):
        for s in a: Nm[ix[s], j] -= 1; Ym[j, ix[s]] += 1
        for s in b: Nm[ix[s], j] += 1
        k[j] = kk
    return sp, Nm, Ym, k

def rhs(x, Nm, Ym, k): return Nm @ (k * np.prod(x[None, :] ** Ym, 1))
def jac(x, Nm, Ym, k):
    n = len(x); Jm = np.zeros((n, n))
    for j in range(len(k)):
        rs = np.where(Ym[j] > 0)[0]
        for s in rs:
            v = k[j] * Ym[j, s] * np.prod([x[o] ** (Ym[j, o] - (o == s)) for o in rs])
            Jm[:, s] += Nm[:, j] * v
    return Jm
def jac_core(x): return jac(x, N, Y, K0)

def Phi(Jc, X, w):
    """Phi(i w) = P(iw) / (iw R_X(iw)) with full characteristic polynomials (determinants)."""
    n = Jc.shape[0]; i = IX[X]; z = 1j * w
    P = np.linalg.det(z * np.eye(n) - Jc)
    keep = [a for a in range(n) if a != i]
    Rr = np.linalg.det(z * np.eye(n - 1) - Jc[np.ix_(keep, keep)])
    return P / (z * Rr)

def binder_from_phi(ph, w):
    """(alpha, beta) giving +-iw, or None if Phi not in open second quadrant"""
    if not (ph.real < 0 and ph.imag > 0): return None
    beta = w * (-ph.real) / ph.imag
    alpha = ph.imag * (beta ** 2 + w ** 2) / w
    return alpha, beta

def n_unstable(Jc, nzero):
    ev = np.linalg.eigvals(Jc); ev = ev[np.argsort(np.abs(ev))][nzero:]
    return int(np.sum(ev.real > 0)), ev
