"""Design study helpers: forward map from the *experimentalist's* knobs to dynamics.

Knobs: honest totals (ERK_T, MEK_T, MKP_T) counting decoy-bound protein, decoy total D_T,
and the binder's (kon, Kd).  Everything else (the Markevich-Hoek-Kholodenko 2004
BIOMD0000000026 ordered-branch constants) is fixed.

This is the inverse of studies/realistic-decoys, which fixed a core steady state and solved
for the binder that puts a pair on the imaginary axis.  Here we go forward: given a reagent
and a concentration, what does the system do?  That is what a design blueprint needs.

Units: nM, s.  kon in nM^-1 s^-1 internally; helpers take M^-1 s^-1.
"""
import os, sys
import numpy as np

H = os.path.dirname(os.path.abspath(__file__))
os.environ.setdefault('R23_SBML', os.path.join(H, '..', '..', 'checks', 'realistic-decoys', 'BIOMD0000000026.xml'))
sys.path.insert(0, os.path.join(H, '..', 'realistic-decoys'))
import rdlib as L  # noqa: E402

SP, IX, PAR = L.SP, L.IX, L.PAR
# which conserved moiety each core species carries, from rmodel's LAW
COMP = {s: [m for m, l in L.LAWS.items() if s in l] for s in SP}
MOIETIES = ['ERK', 'MEK', 'MKP']


def extended(X, kon, koff):
    """Extended network with Z, XZ appended.  kon in nM^-1 s^-1."""
    sp, Nm, Ym, k = L.ext_network(X, kon, koff)
    return sp, Nm, Ym, k


def laws(X, sp):
    """Explicit conservation matrix (rows: ERK, MEK, MKP, DECOY) on the extended species list.

    XZ carries whatever moieties X carries, so the protein totals below are the *honest*
    totals: decoy-bound protein counted.
    """
    W = np.zeros((4, len(sp)))
    for i, m in enumerate(MOIETIES):
        for s in L.LAWS[m]:
            W[i, sp.index(s)] = 1.0
        if m in COMP[X]:
            W[i, sp.index('XZ')] = 1.0
    W[3, sp.index('Z')] = 1.0
    W[3, sp.index('XZ')] = 1.0
    return W


def core_states(ERK_T, MEK_T, MKP_T, ngrid=60):
    """All positive steady states of the core model in the class (ERK_T, MEK_T, MKP_T).

    Uses rmodel's chart: (M, MAPKK, MKP3) free -> state, then solves the three total equations
    by Newton from a log grid of starts.  Returns a list of 11-vectors, deduplicated.
    """
    tgt = np.array([ERK_T, MEK_T, MKP_T])

    def G(u):
        x = L.ss(*np.exp(u))
        return np.array([sum(x[IX[s]] for s in L.LAWS[m]) for m in MOIETIES]) - tgt

    def JG(u):
        g0 = G(u)
        Jm = np.zeros((3, 3))
        for j in range(3):
            du = np.zeros(3)
            du[j] = 1e-6
            Jm[:, j] = (G(u + du) - g0) / 1e-6
        return Jm

    found = []
    lo = np.log(np.array([1e-4 * ERK_T, 1e-4 * MEK_T, 1e-4 * MKP_T]))
    hi = np.log(np.array([ERK_T, MEK_T, MKP_T]))
    rng = np.random.default_rng(7)
    starts = [lo + (hi - lo) * rng.random(3) for _ in range(ngrid)]
    for u0 in starts:
        u = u0.copy()
        ok = False
        for _ in range(80):
            g = G(u)
            if np.max(np.abs(g) / tgt) < 1e-13:
                ok = True
                break
            try:
                du = np.linalg.solve(JG(u), -g)
            except np.linalg.LinAlgError:
                break
            u = u + np.clip(du, -1.0, 1.0)
        if not ok:
            continue
        x = L.ss(*np.exp(u))
        if np.min(x) <= 0:
            continue
        if not any(np.max(np.abs(x - y) / np.maximum(y, 1e-12)) < 1e-6 for y in found):
            found.append(x)
    found.sort(key=lambda x: x[IX['Mpp']])
    return found


def solve_ext(sp, Nm, Ym, k, W, T, x0, tol=1e-12, itmax=200):
    """Newton for the extended steady state with totals T.  Returns (x, residual) or (None, None)."""
    x = np.maximum(x0.copy(), 1e-14)
    for _ in range(itmax):
        F = np.concatenate([L.rhs(x, Nm, Ym, k), W @ x - T])
        Jm = np.vstack([L.jac(x, Nm, Ym, k), W])
        try:
            dx = np.linalg.lstsq(Jm, -F, rcond=None)[0]
        except np.linalg.LinAlgError:
            return None, None
        # damped, positivity-preserving
        s = 1.0
        bad = dx < 0
        if np.any(bad):
            s = min(1.0, 0.8 * np.min(-x[bad] / dx[bad])) if np.any(x[bad] > 0) else 1.0
        xn = x + s * dx
        if np.min(xn) <= 0:
            xn = np.maximum(x + 0.5 * s * dx, x * 1e-6)
        step = np.max(np.abs(xn - x) / np.maximum(np.abs(x), 1e-9))
        x = xn
        if step < tol:
            break
    res = np.max(np.abs(L.rhs(x, Nm, Ym, k))) / max(1.0, np.max(np.abs(x)))
    ok = res < 1e-9 and np.max(np.abs(W @ x - T) / np.maximum(np.abs(T), 1e-9)) < 1e-9 and np.min(x) > 0
    return (x, res) if ok else (None, None)


def spectrum(x, Nm, Ym, k, nzero):
    """Eigenvalues off the conservation kernel, sorted by decreasing real part."""
    ev = np.linalg.eigvals(L.jac(x, Nm, Ym, k))
    ev = ev[np.argsort(np.abs(ev))][nzero:]
    return ev[np.argsort(-ev.real)]


class Design:
    """One reagent: decoy target X, kon (M^-1 s^-1), Kd (nM)."""

    def __init__(self, X, kon_M, Kd_nM):
        self.X = X
        self.kon_M = float(kon_M)
        self.Kd = float(Kd_nM)
        self.kon = self.kon_M / 1e9          # nM^-1 s^-1
        self.koff = self.kon * self.Kd       # s^-1
        self.sp, self.Nm, self.Ym, self.k = extended(X, self.kon, self.koff)
        self.W = laws(X, self.sp)
        self.nzero = 4

    def steady(self, ERK_T, MEK_T, MKP_T, D_T, x0=None):
        T = np.array([ERK_T, MEK_T, MKP_T, D_T])
        if x0 is None:
            core = core_states(ERK_T, MEK_T, MKP_T)
            if not core:
                return []
            out = []
            for c in core:
                x0 = np.concatenate([c, [max(D_T, 1e-9), 1e-9]])
                x, r = solve_ext(self.sp, self.Nm, self.Ym, self.k, self.W, T, x0)
                if x is not None:
                    out.append(x)
            return out
        x, r = solve_ext(self.sp, self.Nm, self.Ym, self.k, self.W, T, x0)
        return [] if x is None else [x]

    def spec(self, x):
        return spectrum(x, self.Nm, self.Ym, self.k, self.nzero)

    def continue_DT(self, ERK_T, MEK_T, MKP_T, D_grid, x_start):
        """Continuation of one branch along D_grid.  Yields (D_T, x, eigenvalues)."""
        x = x_start.copy()
        for D in D_grid:
            T = np.array([ERK_T, MEK_T, MKP_T, D])
            # predictor: put the extra decoy into Z
            xs, r = solve_ext(self.sp, self.Nm, self.Ym, self.k, self.W, T, x)
            if xs is None:
                return
            x = xs
            yield D, x.copy(), self.spec(x)


def hopf_indicator(ev):
    """(max Re over complex pairs, omega of the leading complex pair, max Re over real eigenvalues)."""
    cx = ev[np.abs(ev.imag) > 1e-12]
    rl = ev[np.abs(ev.imag) <= 1e-12]
    if len(cx) == 0:
        return -np.inf, 0.0, (float(rl.real.max()) if len(rl) else -np.inf)
    i = np.argmax(cx.real)
    return float(cx[i].real), float(abs(cx[i].imag)), (float(rl.real.max()) if len(rl) else -np.inf)
