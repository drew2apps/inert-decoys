"""Fold-aware (pseudo-arclength) continuation for the decoy-extended Markevich model.

Two continuations live here.

(A) `branch`: the *titration branch* -- the solution arc of
        V^T F(x) = 0,  W_prot x = T_prot,  (W x)_decoy - D = 0
    in (x, D), started from the decoy-free steady state and followed by
    pseudo-arclength, so it does **not** jump at a saddle-node.  Test functions
    along the arc: (i) the smallest-modulus real eigenvalue of the reduced
    Jacobian (fold), (ii) the largest real part among complex pairs (Hopf),
    (iii) the D-component of the tangent (fold, independent indicator).
    Detected zeros are localised by secant/bisection in arclength.

(B) `hopf_locus`: pseudo-arclength continuation of the augmented Hopf system
        (V^T F, totals, (Wx)_D - D, A u - i w u, c.u - 1) = 0,   A = V^T J(x) V
    in the parameter Kd at fixed kon, i.e. the Hopf locus in the (D_T, Kd) plane.
    Along it we evaluate l1 (Kuznetsov) and the transversality d Re lambda / d D,
    and we test each point for titration-reachability by (A).

V is an *orthonormal* basis of the stoichiometric subspace (so V^T V = I); this
is a different basis from certify.py's rational kernel basis, which is the point:
l1's sign must agree across the two.

Units nM, s.  All double precision; certification is certify.py's job.
"""
import os
import sys
import numpy as np

H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, H)
import dlib as D  # noqa: E402
import rdlib as L  # noqa: E402

MOI = D.MOIETIES


class Model:
    """Extended network for one reagent, with numpy F / J / B and an orthonormal V."""

    def __init__(self, X, kon_M, Kd_nM, ERK_T, MEK_T, MKP_T):
        self.X = X
        self.kon_M = float(kon_M)
        self.kon = self.kon_M / 1e9
        self.Kd = float(Kd_nM)
        self.T = np.array([float(ERK_T), float(MEK_T), float(MKP_T)])
        self.sp, self.Nm, self.Ym, self.k = D.extended(X, self.kon, self.kon * self.Kd)
        self.W = D.laws(X, self.sp)
        self.n = len(self.sp)
        self.iXZ = self.sp.index('XZ')
        self.joff = len(self.k) - 1           # index of the koff reaction
        self.jon = len(self.k) - 2
        # orthonormal basis of ker W
        u, s, vt = np.linalg.svd(self.W)
        self.V = vt[np.sum(s > 1e-9 * s[0]):].T.copy()     # n x d
        self.d = self.V.shape[1]
        # order-2 reaction table for B
        self.quad = []
        for j in range(len(self.k)):
            rs = np.where(self.Ym[j] > 0)[0]
            if len(rs) == 2:
                self.quad.append((j, int(rs[0]), int(rs[1])))
            elif len(rs) == 1 and self.Ym[j, rs[0]] == 2:
                self.quad.append((j, int(rs[0]), int(rs[0])))

    # -- parameter
    def set_Kd(self, Kd):
        self.Kd = float(Kd)
        self.k[self.joff] = self.kon * self.Kd

    # -- maps
    def F(self, x):
        return L.rhs(x, self.Nm, self.Ym, self.k)

    def J(self, x):
        return L.jac(x, self.Nm, self.Ym, self.k)

    def B(self, u, w):
        """D^2F(u,w); exact because every rate is a monomial of degree <= 2."""
        out = np.zeros(self.n, dtype=np.result_type(u, w, np.float64))
        for j, a, b in self.quad:
            t = self.k[j] * (u[a] * w[b] + u[b] * w[a])
            out += self.Nm[:, j] * t
        return out

    def A(self, x):
        return self.V.T @ self.J(x) @ self.V

    # -- derivative of F and J with respect to Kd (through koff = kon*Kd)
    def dF_dKd(self, x):
        return self.Nm[:, self.joff] * (self.kon * x[self.iXZ])

    def dJu_dKd(self, v):
        """d/dKd of J(x) v  (v in species coords)."""
        return self.Nm[:, self.joff] * (self.kon * v[self.iXZ])


# ---------------------------------------------------------------- (A) titration branch
def residual(m, x, Dtot):
    g = np.empty(m.n)
    g[:m.d] = m.V.T @ m.F(x)
    g[m.d:m.d + 3] = m.W[:3] @ x - m.T
    g[m.d + 3] = m.W[3] @ x - Dtot
    return g


def jacobian(m, x):
    """(13 x 14) Jacobian of `residual` with respect to (x, D)."""
    Jg = np.zeros((m.n, m.n + 1))
    Jg[:m.d, :m.n] = m.V.T @ m.J(x)
    Jg[m.d:m.d + 3, :m.n] = m.W[:3]
    Jg[m.d + 3, :m.n] = m.W[3]
    Jg[m.d + 3, m.n] = -1.0
    return Jg


def _tangent(Jg, prev=None):
    _, _, vt = np.linalg.svd(Jg)
    t = vt[-1]
    if prev is not None and np.dot(t, prev) < 0:
        t = -t
    return t / np.linalg.norm(t)


def _newton_pa(m, y0, y_pred, t, tol=1e-11, itmax=25):
    """Newton on (residual, t.(y - y_pred) = 0)."""
    y = y0.copy()
    for _ in range(itmax):
        g = np.empty(m.n + 1)
        g[:m.n] = residual(m, y[:m.n], y[m.n])
        g[m.n] = np.dot(t, y - y_pred)
        Jg = np.vstack([jacobian(m, y[:m.n]), t[None, :]])
        try:
            dy = np.linalg.solve(Jg, -g)
        except np.linalg.LinAlgError:
            return None
        y = y + dy
        sc = np.maximum(np.abs(y), 1.0)
        if np.max(np.abs(dy) / sc) < tol:
            if np.min(y[:m.n]) <= 0:
                return None
            return y
    return None


def bialt(A):
    """The bialternate product 2A (.) I (Kuznetsov eq. 10.76), size d(d-1)/2.

    det(2A (.) I) = prod_{i<j} (lambda_i + lambda_j), so it vanishes exactly when a
    pair of eigenvalues sums to zero: a purely imaginary pair (Hopf) or a neutral
    saddle.  It is a polynomial in A's entries, hence a *smooth* test function --
    unlike any max-over-eigenvalues quantity, it cannot jump when eigenvalues swap.
    """
    d = A.shape[0]
    pairs = [(p, q) for p in range(d) for q in range(p)]
    M = np.zeros((len(pairs), len(pairs)))
    for a, (p, q) in enumerate(pairs):
        for b, (r, s) in enumerate(pairs):
            if r == q:
                v = -A[p, s]
            elif r != p and s == q:
                v = A[p, r]
            elif r == p and s == q:
                v = A[p, p] + A[q, q]
            elif r == p and s != q:
                v = A[q, s]
            elif s == p:
                v = -A[q, r]
            else:
                v = 0.0
            M[a, b] = v
    return M


def tests(m, x):
    """Test functions on the reduced Jacobian A(x).

    Returns (psi_fold, psi_hopf, n_unstable, max Re, eigenvalues) where
      psi_fold = sign det(A)              -- zero exactly at a saddle-node,
      psi_hopf = sign det(2A (.) I)       -- zero exactly at a Hopf (or neutral saddle).
    Only the signs are used (both determinants overflow in magnitude), so A is
    normalised first, which multiplies each determinant by a positive factor.
    """
    A = m.A(x)
    An = A / np.linalg.norm(A)
    sf, _ = np.linalg.slogdet(An)
    sh, _ = np.linalg.slogdet(bialt(An))
    ev = np.linalg.eigvals(A)
    return float(sf), float(sh), int(np.sum(ev.real > 0.0)), float(ev.real.max()), ev


def classify(ev, rtol=1e3):
    """At a located crossing: which eigenvalue is on the axis, and is it real?"""
    i = int(np.argmin(np.abs(ev.real)))
    lam = ev[i]
    is_real = abs(lam.imag) <= rtol * abs(lam.real) or lam.imag == 0.0
    return ('fold' if is_real else 'hopf'), lam


def branch(m, x0, D0=0.0, Dmax=2e5, ds=5.0, ds_max=100.0, ds_min=1e-4, nmax=20000,
           Dmin=-1e-9, collect=False, polish=True, ds_rel=0.0):
    """Pseudo-arclength continuation of the titration branch from (x0, D0).

    Events are detected by a change in the number of unstable eigenvalues, localised
    by bisection in arclength (on that integer detector), classified real/complex,
    and -- for Hopf points -- polished with Newton on the augmented Hopf system, and
    -- for folds -- by bisection on the tangent's D-component (which vanishes exactly
    at a saddle-node).  So the fold test and the Hopf test are independent of each
    other and of the step size.
    """
    y = np.concatenate([x0, [D0]])
    g = residual(m, y[:m.n], y[m.n])
    if np.max(np.abs(g)) > 1e-6 * max(1.0, np.max(np.abs(y))):
        y2 = _newton_pa(m, y, y, np.eye(m.n + 1)[m.n], tol=1e-12)
        if y2 is None:
            return dict(ok=False, why='bad start')
        y = y2
    t = _tangent(jacobian(m, y[:m.n]))
    if t[m.n] < 0:
        t = -t                                      # start by increasing D
    sf, sh, nu, mx, ev = tests(m, y[:m.n])
    arc = [(0.0, y[m.n], nu, mx, float(np.min(y[:m.n])), float(t[m.n]))]
    states = [y.copy()] if collect else None
    events = []
    s = 0.0
    why = 'nmax'
    prev = (y.copy(), t.copy(), nu, s, sf, sh)
    Dmax_reached = y[m.n]
    for it in range(nmax):
        ok = False
        for _ in range(40):
            y_pred = prev[0] + ds * prev[1]
            yn = _newton_pa(m, y_pred, y_pred, prev[1])
            if yn is not None:
                ok = True
                break
            ds *= 0.5
            if ds < ds_min:
                break
        if not ok:
            why = 'step failure (ds < ds_min)'
            break
        tn = _tangent(jacobian(m, yn[:m.n]), prev[1])
        sf2, sh2, nu2, mx2, ev2 = tests(m, yn[:m.n])
        s += ds
        if sh2 != prev[5]:
            e = _locate(m, prev[0], prev[1], ds, prev[5], which='hopf', polish=polish)
            if e:
                e['s'] = prev[3]
                events.append(e)
        if sf2 != prev[4]:
            e = _locate(m, prev[0], prev[1], ds, prev[4], which='fold', polish=False)
            if e:
                e['s'] = prev[3]
                events.append(e)
        arc.append((s, yn[m.n], nu2, mx2, float(np.min(yn[:m.n])), float(tn[m.n])))
        if collect:
            states.append(yn.copy())
        prev = (yn.copy(), tn.copy(), nu2, s, sf2, sh2)
        Dmax_reached = max(Dmax_reached, yn[m.n])
        if yn[m.n] > Dmax:
            why = 'Dmax'
            break
        if yn[m.n] < Dmin:
            why = 'D < 0 (branch turned back past the decoy-free end)'
            break
        ds = min(ds * 1.3, max(ds_max, ds_rel * abs(yn[m.n])))
    out = dict(ok=True, why=why, events=events, arc=arc, n=len(arc),
               D_end=arc[-1][1], D_max_reached=Dmax_reached, s_end=s)
    if collect:
        out['states'] = states
    return out


def _point(m, y, kind, lam, extra=None):
    sf, sh, nu, mx, ev = tests(m, y[:m.n])
    out = dict(kind=kind, D=float(y[m.n]), omega=float(abs(lam.imag)),
               lam_re=float(lam.real), x=y[:m.n].tolist(), maxRe=float(mx),
               n_unstable=nu, min_x=float(np.min(y[:m.n])),
               spectrum=[[float(z.real), float(z.imag)] for z in ev])
    if extra:
        out.update(extra)
    return out


def _locate(m, y0, t0, ds, s_lo, which='hopf', itmax=80, polish=True):
    """Bisect in arclength on the sign of the chosen test function."""
    idx = 0 if which == 'fold' else 1
    a, b = 0.0, ds
    ylo, yhi = y0, None
    for _ in range(itmax):
        mid = 0.5 * (a + b)
        yp = y0 + mid * t0
        ym = _newton_pa(m, yp, yp, t0)
        if ym is None:
            break
        sv = tests(m, ym[:m.n])[idx]
        if sv == s_lo:
            a, ylo = mid, ym
        else:
            b, yhi = mid, ym
        if b - a < 1e-14 * max(ds, 1.0):
            break
    if yhi is None:
        return None
    y = 0.5 * (ylo + yhi)
    ev = np.linalg.eigvals(m.A(y[:m.n]))
    nu_lo = tests(m, ylo[:m.n])[2]
    nu_hi = tests(m, yhi[:m.n])[2]
    extra = dict(d_n_unstable=int(nu_hi - nu_lo),
                 direction=('rising' if nu_hi > nu_lo else
                            'falling' if nu_hi < nu_lo else 'no stability change'),
                 tangent_D=float(t0[m.n]))
    if which == 'fold':
        lam = ev[int(np.argmin(np.abs(ev)))]
        return _point(m, y, 'fold', lam, extra)
    # Hopf (or neutral saddle): the eigenvalue pair that reaches the axis
    cand = [z for z in ev if z.imag > 0]
    if not cand:
        extra['note'] = 'det(2A o I) changed sign with no complex pair: neutral saddle'
        lam = ev[int(np.argmin(np.abs(ev.real)))]
        return _point(m, y, 'neutral_saddle', lam, extra)
    lam = min(cand, key=lambda z: abs(z.real))
    if abs(lam.real) > 0.5 * abs(lam.imag):
        extra['note'] = 'no complex pair near the axis: neutral saddle'
        return _point(m, y, 'neutral_saddle', lam, extra)
    if polish:
        w0 = abs(lam.imag)
        z0 = seed_hopf(m, y[m.n], y[:m.n], w0)
        z = hopf_newton(m, z0)
        if z is not None and abs(z[m.n] - y[m.n]) < max(1.0, 0.05 * abs(y[m.n])):
            w = float(z[m.n + 1 + 2 * m.d])
            u = z[m.n + 1:m.n + 1 + m.d] + 1j * z[m.n + 1 + m.d:m.n + 1 + 2 * m.d]
            l1, _ = l1_of(m, z[:m.n], u, w)
            yv = np.concatenate([z[:m.n], [z[m.n]]])
            tr = float(transversality(m, z[:m.n], z[m.n], abs(w)))
            extra.update(polished=True, l1=l1, dRe_dD=tr,
                         direction=('rising' if tr * (1.0 if t0[m.n] > 0 else -1.0) > 0
                                    else 'falling'))
            return _point(m, yv, 'hopf', 1j * w, extra)
        extra.update(polished=False)
    return _point(m, y, 'hopf', lam, extra)


def decoy_free_state(m, D0=1e-9):
    """The decoy-free steady state(s) at the model's totals (D_T -> 0).

    The initial guess for (Z, XZ) must respect the binding equilibrium: for a tight
    binder almost all of a trace of decoy is bound, so Z ~ Kd * XZ / x_X, not ~ D_T.
    """
    core = D.core_states(*m.T)
    out = []
    iX = m.sp.index(m.X)
    for c in core:
        xX = max(c[iX], 1e-9)
        for frac in (1 - 1e-9, 0.5, 1e-9):
            XZ0 = frac * D0
            Z0 = max(D0 - XZ0, 1e-30)
            x0 = np.concatenate([c, [Z0, max(XZ0, 1e-30)]])
            x, r = D.solve_ext(m.sp, m.Nm, m.Ym, m.k, m.W,
                               np.array([m.T[0], m.T[1], m.T[2], D0]), x0)
            if x is not None:
                out.append(x)
                break
    return out


# ---------------------------------------------------------------- (B) Hopf locus
def hopf_residual(m, z):
    """z = (x[n], D, a[d], b[d], omega); returns the 2d+n+2-vector (length n+2+2d)."""
    n, d = m.n, m.d
    x = z[:n]
    Dt = z[n]
    u = z[n + 1:n + 1 + d] + 1j * z[n + 1 + d:n + 1 + 2 * d]
    w = z[n + 1 + 2 * d]
    g = np.empty(n + 2 + 2 * d)
    g[:n] = residual(m, x, Dt)
    Au = m.V.T @ (m.J(x) @ (m.V @ u)) - 1j * w * u
    g[n:n + d] = Au.real
    g[n + d:n + 2 * d] = Au.imag
    nz = np.dot(m.cfix, u) - 1.0
    g[n + 2 * d] = nz.real
    g[n + 2 * d + 1] = nz.imag
    return g


def hopf_jac(m, z):
    n, d = m.n, m.d
    N = n + 2 + 2 * d
    x = z[:n]
    u = z[n + 1:n + 1 + d] + 1j * z[n + 1 + d:n + 1 + 2 * d]
    w = z[n + 1 + 2 * d]
    Jg = np.zeros((N, N))
    Jg[:n, :n + 1] = jacobian(m, x)
    Jm = m.J(x)
    Au = m.V.T @ Jm @ m.V
    lu = m.V @ u
    # d/dx
    dx = np.zeros((d, n), dtype=complex)
    for mm in range(n):
        em = np.zeros(n)
        em[mm] = 1.0
        dx[:, mm] = m.V.T @ m.B(em, lu)
    Jg[n:n + d, :n] = dx.real
    Jg[n + d:n + 2 * d, :n] = dx.imag
    # d/du (a then b)
    M = Au - 1j * w * np.eye(d)
    Jg[n:n + d, n + 1:n + 1 + d] = M.real
    Jg[n + d:n + 2 * d, n + 1:n + 1 + d] = M.imag
    Jg[n:n + d, n + 1 + d:n + 1 + 2 * d] = (1j * M).real
    Jg[n + d:n + 2 * d, n + 1 + d:n + 1 + 2 * d] = (1j * M).imag
    # d/domega
    dw = -1j * u
    Jg[n:n + d, n + 1 + 2 * d] = dw.real
    Jg[n + d:n + 2 * d, n + 1 + 2 * d] = dw.imag
    # normalisation
    Jg[n + 2 * d, n + 1:n + 1 + d] = m.cfix.real
    Jg[n + 2 * d + 1, n + 1:n + 1 + d] = m.cfix.imag
    Jg[n + 2 * d, n + 1 + d:n + 1 + 2 * d] = (1j * m.cfix).real
    Jg[n + 2 * d + 1, n + 1 + d:n + 1 + 2 * d] = (1j * m.cfix).imag
    return Jg


def hopf_dKd(m, z):
    """dG/dKd of the augmented system."""
    n, d = m.n, m.d
    x = z[:n]
    u = z[n + 1:n + 1 + d] + 1j * z[n + 1 + d:n + 1 + 2 * d]
    g = np.zeros(n + 2 + 2 * d)
    g[:d] = m.V.T @ m.dF_dKd(x)
    c = m.V.T @ m.dJu_dKd(m.V @ u)
    g[n:n + d] = c.real
    g[n + d:n + 2 * d] = c.imag
    return g


def hopf_newton(m, z, Kd=None, tol=1e-12, itmax=60):
    if Kd is not None:
        m.set_Kd(Kd)
    z = z.copy()
    for _ in range(itmax):
        g = hopf_residual(m, z)
        try:
            dz = np.linalg.solve(hopf_jac(m, z), -g)
        except np.linalg.LinAlgError:
            return None
        z = z + dz
        if np.max(np.abs(dz) / np.maximum(np.abs(z), 1.0)) < tol:
            return z if np.min(z[:m.n]) > 0 else None
    return None


def seed_hopf(m, D_hopf, x_hopf, omega):
    """Build z and the normalisation row c from an approximate Hopf point."""
    A = m.A(x_hopf)
    ev, R = np.linalg.eig(A)
    i = int(np.argmin(np.abs(ev - 1j * omega)))
    q = R[:, i]
    q = q / np.linalg.norm(q)
    m.cfix = q.conj()
    z = np.concatenate([x_hopf, [D_hopf], q.real, q.imag, [omega]])
    return z


def l1_of(m, x, u, w):
    """Kuznetsov l1 in the orthonormal basis (double precision)."""
    A = m.A(x)
    d = m.d
    ev, R = np.linalg.eig(A)
    i = int(np.argmin(np.abs(ev - 1j * w)))
    lam = ev[i]
    q = R[:, i]
    evT, RT = np.linalg.eig(A.T)
    j = int(np.argmin(np.abs(evT - lam)))
    r = RT[:, j]                       # r^T A = lam r^T
    s = np.dot(r, q)
    if abs(s) < 1e-300:
        return np.nan, np.nan
    pk = r / s
    lift = lambda v: m.V @ v
    proj = lambda y: m.V.T @ y
    qb = q.conj()
    Bqq = proj(m.B(lift(q), lift(q)))
    Bqqb = proj(m.B(lift(q), lift(qb)))
    try:
        h11 = np.linalg.solve(A, Bqqb)
        h20 = np.linalg.solve(2j * w * np.eye(d) - A, Bqq)
    except np.linalg.LinAlgError:
        # A singular: the locus is at (or very near) a fold-Hopf point, where l1 is
        # not defined.  Report NaN rather than crashing; the caller stops there.
        return np.nan, np.nan
    t1 = proj(m.B(lift(q), lift(h11)))
    t2 = proj(m.B(lift(qb), lift(h20)))
    acc = np.dot(pk, -2 * t1 + t2)
    return float(acc.real / (2 * w)), float(lam.real)


def transversality(m, x, Dt, w, h_rel=1e-6):
    """d Re lambda / d D_T along the branch, by a central difference of the
    constrained solve (the branch is parameterised by D here, which is exactly
    the quantity the Hopf transversality condition needs)."""
    out = []
    for sgn in (-1.0, 1.0):
        hD = h_rel * Dt
        Dn = Dt + sgn * hD
        y = np.concatenate([x, [Dn]])
        e = np.zeros(m.n + 1)
        e[m.n] = 1.0
        yn = _newton_pa(m, y, y, e)
        if yn is None:
            return np.nan
        ev = np.linalg.eigvals(m.A(yn[:m.n]))
        i = int(np.argmin(np.abs(ev - 1j * w)))
        out.append((ev[i].real, Dn))
    return (out[1][0] - out[0][0]) / (out[1][1] - out[0][1])


def hopf_locus(m, z0, Kd0, Kd_lo, Kd_hi, ds=0.02, ds_max=0.25, nmax=4000, verbose=False):
    """Pseudo-arclength continuation of the Hopf point in (z, log Kd).

    Returns a list of points, each with Kd, D_T, omega, l1, transversality,
    the fold-test of the Hopf eigenvalue pair's simplicity (gap to the next
    eigenvalue), and the number of eigenvalues with positive real part.
    """
    n, d = m.n, m.d
    N = n + 2 + 2 * d
    m.set_Kd(Kd0)
    z = hopf_newton(m, z0)
    if z is None:
        return []
    pts = []
    v = np.concatenate([z, [np.log(Kd0)]])

    def big_res(v):
        m.set_Kd(np.exp(v[N]))
        return hopf_residual(m, v[:N])

    def big_jac(v):
        m.set_Kd(np.exp(v[N]))
        Jg = np.zeros((N, N + 1))
        Jg[:, :N] = hopf_jac(m, v[:N])
        Jg[:, N] = hopf_dKd(m, v[:N]) * np.exp(v[N])
        return Jg

    def scale_of(v):
        S = np.maximum(np.abs(v), 1e-3 * np.max(np.abs(v)))
        S[N] = 1.0                   # log Kd is already O(1)
        return S

    S = scale_of(v)
    t = _tangent(big_jac(v) * S[None, :])
    if t[N] < 0:
        t = -t
    if ds < 0:                       # follow the locus towards smaller Kd
        t = -t
        ds = -ds
    for it in range(nmax):
        Amat = m.A(v[:n])
        ev = np.linalg.eigvals(Amat)
        w = v[n + 1 + 2 * d]
        rl = ev[ev.imag == 0.0]
        lam_real_min = float(rl.real[np.argmin(np.abs(rl.real))]) if len(rl) else float('nan')
        u = v[n + 1:n + 1 + d] + 1j * v[n + 1 + d:n + 1 + 2 * d]
        l1, rel = l1_of(m, v[:n], u, w)
        others = ev[np.abs(ev - 1j * w) > 0.5 * w]
        others = others[np.abs(others + 1j * w) > 0.5 * w]
        pts.append(dict(Kd=float(np.exp(v[N])), D_T=float(v[n]), omega=float(w),
                        period_min=float(2 * np.pi / w / 60), l1=l1,
                        gap=float(np.min(np.abs(ev - 1j * w)[np.argsort(np.abs(ev - 1j * w))[1:]])),
                        max_other_Re=float(others.real.max()) if len(others) else -np.inf,
                        n_pos=int(np.sum(ev.real > 1e-12)),
                        tKd=float(t[N]), lam_real_min=lam_real_min,
                        detA_sign=float(np.sign(np.linalg.slogdet(Amat / np.linalg.norm(Amat))[0])),
                        x=v[:n].tolist()))
        if w < 1e-5:
            pts[-1]['stop'] = 'omega -> 0 (period > 100 h): locus leaves the physical range'
            break
        if not np.isfinite(l1):
            pts[-1]['stop'] = 'l1 undefined (A singular: fold-Hopf)'
            break
        if verbose and it % 20 == 0:
            print('  Kd=%.4g D=%.6g T=%.3g min l1=%.3g' % (pts[-1]['Kd'], pts[-1]['D_T'],
                                                           pts[-1]['period_min'], l1), flush=True)
        ok = False
        for _ in range(40):
            vp = v + ds * (S * t)
            vn = _newton_big(m, vp, t / S, big_res, big_jac, N)
            if vn is not None:
                ok = True
                break
            ds *= 0.5
            if ds < 1e-8:
                break
        if not ok:
            break
        Sn = scale_of(vn)
        t = _tangent(big_jac(vn) * Sn[None, :], t * S / Sn)
        pts[-1]['tKd'] = float(t[N])
        v, S = vn, Sn
        ds = min(ds * 1.25, ds_max)
        if not (Kd_lo <= np.exp(v[N]) <= Kd_hi):
            break
    return pts


def _newton_big(m, vp, t, big_res, big_jac, N, tol=1e-11, itmax=25):
    v = vp.copy()
    for _ in range(itmax):
        g = np.empty(N + 1)
        g[:N] = big_res(v)
        g[N] = np.dot(t, v - vp)
        Jg = np.vstack([big_jac(v), t[None, :]])
        try:
            dv = np.linalg.solve(Jg, -g)
        except np.linalg.LinAlgError:
            return None
        v = v + dv
        if np.max(np.abs(dv) / np.maximum(np.abs(v), 1.0)) < tol:
            return v if np.min(v[:m.n]) > 0 else None
    return None
