"""Trial (b): interval-certified Hopf point and first Lyapunov coefficient, in Arb ball arithmetic
(python-flint).  Independent re-implementation: the network, its Jacobian and the bilinear form are
rebuilt here from the SBML parse, not imported from the studies side.

Rigour claims, precisely:
  * `enclose_state(..)` runs a Krawczyk test.  If it returns a box, then for EVERY value of the
    decoy total in the given interval there is EXACTLY ONE steady state in that box.
  * eigenvalues and eigenvectors come from `acb_mat.eig`, which returns rigorous enclosures.
  * the two linear solves in Kuznetsov's l1 use `acb_mat.solve`, also rigorous.
  * therefore a returned l1 enclosure that excludes 0 certifies the criticality, and a sign change
    of the certified Re(lambda) across a decoy-total bracket certifies that a Hopf point exists in it.

Units nM, s.  Kuznetsov (1998) eq. 3.20 with C = 0 (every reaction here is mass action of total
order <= 2 in distinct species, so f is exactly quadratic).
"""
import os, sys, xml.etree.ElementTree as ET
from fractions import Fraction
import flint

SBML = os.environ.get('R23_SBML', os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                               '..', 'realistic-decoys', 'BIOMD0000000026.xml'))
flint.ctx.prec = 400


def _eye(n):
    m = flint.arb_mat(n, n)
    for i in range(n):
        m[i, i] = flint.arb(1)
    return m


def _eyec(n):
    m = flint.acb_mat(n, n)
    for i in range(n):
        m[i, i] = flint.acb(1)
    return m


def arb(x):
    """Exact ball from a Python float / int / Fraction."""
    if isinstance(x, flint.arb):
        return x
    if isinstance(x, Fraction):
        return flint.arb(x.numerator) / flint.arb(x.denominator)
    f = Fraction(x)
    return flint.arb(f.numerator) / flint.arb(f.denominator)


# ---------------------------------------------------------------- network (own SBML parse)
def load_core():
    t = ET.parse(SBML).getroot()
    ns = t.tag.split('}')[0] + '}'
    sp = [s.attrib['id'] for s in t.iter(ns + 'species')]
    # The published constants are decimal strings; they are converted to the exact rationals they denote
    # (0.02 -> 1/50).  PROP38_CONSTS=binary reproduces the earlier conversion (nearest double, then exact), which
    # certifies a vector field whose rates differ from the published ones in the last bits.
    if os.environ.get('PROP38_CONSTS') == 'binary':
        par = {p.attrib['id']: Fraction(float(p.attrib['value'])) for p in t.iter(ns + 'parameter')}
    else:
        par = {p.attrib['id']: Fraction(p.attrib['value']) for p in t.iter(ns + 'parameter')}
    rx = []
    for r in t.iter(ns + 'reaction'):
        rea = [x.attrib['species'] for x in r.find(ns + 'listOfReactants')]
        pro = [x.attrib['species'] for x in r.find(ns + 'listOfProducts')]
        law = ' '.join(e.text.strip() for e in r.find(ns + 'kineticLaw').iter() if e.text and e.text.strip())
        toks = [w for w in law.split() if w != 'uVol']
        kf = toks[0]
        assert kf in par and toks[1:1 + len(rea)] == rea
        rx.append((rea, pro, par[kf]))
        rest = toks[1 + len(rea):]
        if rest:
            kr = rest[0]
            assert kr in par and rest[1:] == pro
            rx.append((pro, rea, par[kr]))
    return sp, rx


LAW = {'ERK': ['M', 'Mp', 'Mpp', 'M_MAPKK', 'Mp_MAPKK', 'Mpp_MKP3', 'Mp_MKP3_dep', 'Mp_MKP3', 'M_MKP3'],
       'MEK': ['MAPKK', 'M_MAPKK', 'Mp_MAPKK'],
       'MKP': ['MKP3', 'Mpp_MKP3', 'Mp_MKP3_dep', 'Mp_MKP3', 'M_MKP3']}


def binder_rates(kon_M, Kd):
    """kon (nM^-1 s^-1) and koff = kon*Kd (s^-1) as exact rationals from the decimal values of kon in M^-1 s^-1
    and Kd in nM (kon_M = 1.6e5 -> kon = 16/100000).  PROP38_CONSTS=binary: the earlier convention
    kon = fl(kon_M/1e9), koff = fl(kon*Kd), each then taken exactly."""
    if os.environ.get('PROP38_CONSTS') == 'binary':
        k = float(kon_M) / 1e9
        return Fraction(k), Fraction(k * float(Kd))
    kon = Fraction(repr(float(kon_M))) / 10 ** 9
    return kon, kon * Fraction(repr(float(Kd)))


class Net:
    """Extended network with the decoy X + Z <-> XZ, in exact rational stoichiometry."""

    def __init__(self, X, kon, koff):
        # kon, koff must be exact (Fraction or decimal string): a float here would silently change the model
        assert isinstance(kon, (Fraction, str)) and isinstance(koff, (Fraction, str)), (kon, koff)
        csp, crx = load_core()
        self.sp = csp + ['Z', 'XZ']
        self.rx = [(a, b, k) for a, b, k in crx] + [([X, 'Z'], ['XZ'], Fraction(kon)),
                                                    (['XZ'], [X, 'Z'], Fraction(koff))]
        self.X = X
        self.n = len(self.sp)
        self.ix = {s: i for i, s in enumerate(self.sp)}
        # stoichiometry (integers) and reactant index lists
        self.Nst = [[0] * len(self.rx) for _ in range(self.n)]
        self.reac = []
        for j, (a, b, k) in enumerate(self.rx):
            for s in a:
                self.Nst[self.ix[s]][j] -= 1
            for s in b:
                self.Nst[self.ix[s]][j] += 1
            self.reac.append([self.ix[s] for s in a])
        self.k = [arb(k) for _, _, k in self.rx]
        # conservation rows: ERK, MEK, MKP (XZ counted when X carries the moiety), decoy
        self.W = []
        for m in ['ERK', 'MEK', 'MKP']:
            row = [0] * self.n
            for s in LAW[m]:
                row[self.ix[s]] = 1
            if X in LAW[m]:
                row[self.ix['XZ']] = 1
            self.W.append(row)
        row = [0] * self.n
        row[self.ix['Z']] = 1
        row[self.ix['XZ']] = 1
        self.W.append(row)
        # basis of the stoichiometric subspace: integer kernel of W (rational RREF)
        self.V = self._kernel_basis()

    def _kernel_basis(self):
        """Rational basis (n x d) of {v : W v = 0}, as a list of columns."""
        m = [[Fraction(c) for c in r] for r in self.W]
        rows, cols = len(m), self.n
        piv = []
        r = 0
        for c in range(cols):
            p = next((i for i in range(r, rows) if m[i][c] != 0), None)
            if p is None:
                continue
            m[r], m[p] = m[p], m[r]
            pv = m[r][c]
            m[r] = [v / pv for v in m[r]]
            for i in range(rows):
                if i != r and m[i][c] != 0:
                    f = m[i][c]
                    m[i] = [a - f * b for a, b in zip(m[i], m[r])]
            piv.append(c)
            r += 1
            if r == rows:
                break
        free = [c for c in range(cols) if c not in piv]
        basis = []
        for fc in free:
            v = [Fraction(0)] * cols
            v[fc] = Fraction(1)
            for i, pc in enumerate(piv):
                v[pc] = -m[i][fc]
            basis.append(v)
        return basis  # list of d vectors of length n

    # ---- maps, all on ball vectors (lists of arb/acb)
    def rate(self, x):
        out = []
        for j in range(len(self.rx)):
            v = self.k[j]
            for i in self.reac[j]:
                v = v * x[i]
            out.append(v)
        return out

    def F(self, x):
        v = self.rate(x)
        return [sum((self.Nst[i][j] * v[j] for j in range(len(v)) if self.Nst[i][j]), arb(0)) for i in range(self.n)]

    def J(self, x):
        """Full n x n Jacobian as a list of rows."""
        Jm = [[arb(0)] * self.n for _ in range(self.n)]
        for j in range(len(self.rx)):
            rs = self.reac[j]
            for s in rs:
                v = self.k[j]
                for o in rs:
                    if o != s:
                        v = v * x[o]
                for i in range(self.n):
                    if self.Nst[i][j]:
                        Jm[i][s] = Jm[i][s] + self.Nst[i][j] * v
        return Jm

    def B(self, u, w):
        """Bilinear form B(u,w)_i = sum_j N_ij k_j (u_a w_b + u_b w_a) over order-2 reactions."""
        out = [flint.acb(0)] * self.n
        for j in range(len(self.rx)):
            rs = self.reac[j]
            if len(rs) != 2:
                continue
            a, b = rs
            t = self.k[j] * (u[a] * w[b] + u[b] * w[a])
            for i in range(self.n):
                if self.Nst[i][j]:
                    out[i] = out[i] + self.Nst[i][j] * t
        return out


# ---------------------------------------------------------------- Krawczyk on the steady state
def _mat(rows):
    return flint.arb_mat([[r for r in row] for row in rows])


def enclose_state(net, T, x_mid, rad_rel=1e-13, tries=20):
    """Krawczyk test for G(x) = (V^T F(x), W x - T) = 0 on a box around x_mid.

    T is a list of 4 balls (the decoy total may be an interval).  Returns a list of balls
    enclosing the unique steady state in the box, or None if the test fails.
    """
    n = net.n
    d = len(net.V)
    Vt = [[arb(c) for c in v] for v in net.V]          # d x n

    def G(x):
        f = net.F(x)
        g = [sum((Vt[a][i] * f[i] for i in range(n)), arb(0)) for a in range(d)]
        g += [sum((net.W[a][i] * x[i] for i in range(n)), arb(0)) - T[a] for a in range(4)]
        return g

    def Gp(x):
        Jm = net.J(x)
        rows = []
        for a in range(d):
            rows.append([sum((Vt[a][i] * Jm[i][c] for i in range(n)), arb(0)) for c in range(n)])
        for a in range(4):
            rows.append([arb(net.W[a][c]) for c in range(n)])
        return rows

    xm = [arb(v) for v in x_mid]
    # Newton refinement of the *midpoint* (point arithmetic: re-centre after every step)
    for _ in range(40):
        g = G(xm)
        A = _mat(Gp(xm))
        try:
            dx = A.solve(flint.arb_mat([[-v] for v in g]))
        except Exception:
            return None
        xm = [(xm[i] + dx[i, 0]).mid() for i in range(n)]
    try:
        Y = _mat(Gp(xm)).inv()
    except Exception:
        return None
    scale = max(float(abs(v.mid())) for v in xm)
    eye = _eye(n)
    gm = G(xm)
    Km = Y * flint.arb_mat([[-v] for v in gm])

    def krawczyk(box):
        M = eye - Y * _mat(Gp(box))
        diff = [box[i] - xm[i] for i in range(n)]
        return [xm[i] + Km[i, 0] + sum((M[i, j] * diff[j] for j in range(n)), arb(0)) for i in range(n)]

    # per-component seed radius from the Krawczyk correction itself (not from |x_i|): with an
    # interval parameter the solution arc, not the species magnitude, sets the needed width.
    seed = [abs(float(Km[i, 0].mid())) + float(Km[i, 0].rad()) + 1e-30 * scale for i in range(n)]
    for t in range(tries):
        mult = 2.0 ** t
        box = [xm[i] + flint.arb(0, mult * seed[i] + rad_rel * max(abs(float(xm[i].mid())), 1e-9 * scale))
               for i in range(n)]
        # epsilon-inflation (Rump): inflate the Krawczyk image and retest a few times
        for _ in range(6):
            Kr = krawczyk(box)
            if all(_strict_in(Kr[i], box[i]) for i in range(n)):
                return Kr
            box = [xm[i] + (Kr[i] - xm[i]) * arb(1.3) + flint.arb(0, 1e-30 * max(abs(float(xm[i].mid())), 1e-9 * scale))
                   for i in range(n)]
    return None


def excl0(a):
    """True if the ball a provably excludes 0.  Decided inside Arb (not in float)."""
    try:
        return not a.contains(flint.arb(0))
    except Exception:
        return False


def _strict_in(a, b):
    """a strictly inside b, decided by Arb's own interior test ."""
    try:
        return b.contains_interior(a)
    except Exception:
        # older python-flint: fall back to an arithmetic test that is still done in arb
        try:
            lo = (a.mid() - a.rad()) - (b.mid() - b.rad())
            hi = (b.mid() + b.rad()) - (a.mid() + a.rad())
            return bool(lo > 0) and bool(hi > 0)
        except Exception:
            return False


def positive_state(xbox):
    """True if every component of the enclosed state is provably > 0 ."""
    return all(bool(v > flint.arb(0)) for v in xbox)


# ---------------------------------------------------------------- certified spectrum and l1
def reduced_jacobian(net, xbox):
    """A = (V^T V)^{-1} V^T J V on the stoichiometric subspace (ball matrix)."""
    n, d = net.n, len(net.V)
    V = flint.arb_mat([[arb(net.V[c][i]) for c in range(d)] for i in range(n)])
    Jm = net.J(xbox)
    Jb = flint.arb_mat([[Jm[i][j] for j in range(n)] for i in range(n)])
    VtV = V.transpose() * V
    return VtV.solve(V.transpose() * Jb * V), V


def hopf_pair(net, xbox, want_w=None):
    """Enclosure of the eigenvalue of largest real part among complex pairs, with its right and
    left eigenvectors (columns / rows of the verified diagonalisation)."""
    A, V = reduced_jacobian(net, xbox)
    Ac = flint.acb_mat(A)
    E, Lm, Rm = Ac.eig(left=True, right=True, algorithm='rump', nonstop=True)
    best = None
    for i, lam in enumerate(E):
        im = lam.imag
        if float(abs(im.mid())) <= float(im.rad()) * 4 + 1e-14:
            continue  # cannot separate from real
        if float(im.mid()) <= 0:
            continue  # take the pair member with positive imaginary part
        key = float(lam.real.mid())
        if want_w is not None and abs(float(im.mid()) - want_w) > 0.3 * want_w:
            continue
        if best is None or key > best[0]:
            best = (key, i, lam)
    if best is None:
        return None
    _, i, lam = best
    q = [Rm[r, i] for r in range(Rm.nrows())]
    p = [Lm[i, c] for c in range(Lm.ncols())]   # left eigenvector as a row
    return dict(A=A, V=V, lam=lam, q=q, p=p, idx=i)


def l1_enclosure(net, xbox, want_w=None):
    """Certified enclosure of the first Lyapunov coefficient (sign is what matters)."""
    hp = hopf_pair(net, xbox, want_w=want_w)
    if hp is None:
        return None
    A, V, lam, q, p = hp['A'], hp['V'], hp['lam'], hp['q'], hp['p']
    d = len(q)
    w = lam.imag
    # lift q to species coordinates
    def lift(u):
        return [sum((flint.acb(V[i, c]) * u[c] for c in range(d)), flint.acb(0)) for i in range(net.n)]

    def project(y):
        Vc = flint.acb_mat(V)
        VtV = flint.acb_mat(V.transpose() * V)
        rhs = Vc.transpose() * flint.acb_mat([[v] for v in y])
        s = VtV.solve(rhs)
        return [s[c, 0] for c in range(d)]

    # normalisation: Kuznetsov wants <p, q> = conj(p)^T q = 1.  Arb's left eigenvectors satisfy
    # p A = lam p (row), so the Kuznetsov adjoint is conj(p); <p_K, q> = sum p_i q_i.
    s = sum((p[i] * q[i] for i in range(d)), flint.acb(0))
    if not (excl0(s.real) or excl0(s.imag)):
        return None
    pk = [pi / s for pi in p]          # now sum pk_i q_i = 1

    qb = [x.conjugate() for x in q]
    Bqq = project(net.B(lift(q), lift(q)))
    Bqqb = project(net.B(lift(q), lift(qb)))
    Ac = flint.acb_mat(A)
    I = _eyec(d)
    try:
        h11 = Ac.solve(flint.acb_mat([[-v] for v in Bqqb]))
    except Exception:
        return None
    h11 = [-h11[c, 0] for c in range(d)]            # A h11 = B(q, qbar)
    M2 = flint.acb_mat([[(2 * flint.acb(0, 1) * w) * I[r, c] - Ac[r, c] for c in range(d)] for r in range(d)])
    try:
        h20 = M2.solve(flint.acb_mat([[v] for v in Bqq]))
    except Exception:
        return None
    h20 = [h20[c, 0] for c in range(d)]
    t1 = project(net.B(lift(q), lift(h11)))
    t2 = project(net.B(lift(qb), lift(h20)))
    acc = sum((pk[i] * (-2 * t1[i] + t2[i]) for i in range(d)), flint.acb(0))
    l1 = acc.real / (2 * w)
    return dict(l1=l1, omega=w, Re_lambda=lam.real, lam=lam)


# ---------------------------------------------------------------- verified eigenpairs
def _matc(rows):
    return flint.acb_mat([[c for c in row] for row in rows])


def _cradius(a):
    return max(float(a.real.rad()), float(a.imag.rad()))


def _strict_in_c(a, b):
    return _strict_in(a.real, b.real) and _strict_in(a.imag, b.imag)


def verify_eigenpair(Ab, q0, lam0, tries=30):
    """Krawczyk verification of A q = lam q, c.q = 1, with A a BALL matrix.

    Arb's acb_mat.eig loses a lot on a wide A, especially for the left eigenvector of a
    non-normal matrix.  This refines and then verifies, giving enclosures that are tight
    enough for the l1 formula.  q0, lam0 are approximate (point) values.
    Returns (q_balls, lam_ball) or None.
    """
    d = Ab.nrows()
    Am = flint.acb_mat([[Ab[i, j].mid() for j in range(d)] for i in range(d)])  # midpoint matrix
    c = [flint.acb(v).conjugate() for v in q0]                                  # normalisation row

    def H(z, Amat):
        q = z[:d]
        lam = z[d]
        out = [sum((Amat[i, j] * q[j] for j in range(d)), flint.acb(0)) - lam * q[i] for i in range(d)]
        out.append(sum((c[j] * q[j] for j in range(d)), flint.acb(0)) - 1)
        return out

    def Hp(z, Amat):
        q = z[:d]
        lam = z[d]
        rows = []
        for i in range(d):
            rows.append([Amat[i, j] - (lam if i == j else flint.acb(0)) for j in range(d)] + [-q[i]])
        rows.append(list(c) + [flint.acb(0)])
        return rows

    z = [flint.acb(v) for v in q0] + [flint.acb(lam0)]
    # Newton at the midpoint matrix
    for _ in range(50):
        hv = H(z, Am)
        try:
            dz = _matc(Hp(z, Am)).solve(flint.acb_mat([[-v] for v in hv]))
        except Exception:
            return None
        z = [(z[i] + dz[i, 0]).mid() if hasattr(z[i], 'mid') else z[i] + dz[i, 0] for i in range(d + 1)]
        z = [flint.acb(v.real.mid(), v.imag.mid()) for v in z]
    try:
        Y = _matc(Hp(z, Am)).inv()
    except Exception:
        return None
    hv = H(z, Ab)                      # residual against the BALL matrix
    Km = Y * flint.acb_mat([[-v] for v in hv])
    eye = _eyec(d + 1)
    seed = [abs(complex(Km[i, 0].real.mid(), Km[i, 0].imag.mid())) + _cradius(Km[i, 0]) + 1e-40
            for i in range(d + 1)]
    for t in range(tries):
        mult = 2.0 ** t
        box = [flint.acb(flint.arb(z[i].real, mult * seed[i]), flint.arb(z[i].imag, mult * seed[i]))
               for i in range(d + 1)]
        for _ in range(6):
            M = eye - Y * _matc(Hp(box, Ab))
            diff = [box[i] - z[i] for i in range(d + 1)]
            Kr = [z[i] + Km[i, 0] + sum((M[i, j] * diff[j] for j in range(d + 1)), flint.acb(0))
                  for i in range(d + 1)]
            if all(_strict_in_c(Kr[i], box[i]) for i in range(d + 1)):
                return Kr[:d], Kr[d]
            box = [z[i] + (Kr[i] - z[i]) * flint.acb(1.3) for i in range(d + 1)]
    return None


def l1_enclosure_v(net, xbox, want_w):
    """As l1_enclosure, but with Krawczyk-verified right and left eigenpairs."""
    A, V = reduced_jacobian(net, xbox)
    d = A.nrows()
    Ac = flint.acb_mat(A)
    Amid = flint.acb_mat([[Ac[i, j].mid() for j in range(d)] for i in range(d)])
    E, Lm, Rm = Amid.eig(left=True, right=True, nonstop=True)
    cand = [(i, lam) for i, lam in enumerate(E)
            if float(lam.imag.mid()) > 0 and abs(float(lam.imag.mid()) - want_w) < 0.3 * want_w]
    if not cand:
        return None
    i = max(cand, key=lambda t: float(t[1].real.mid()))[0]
    q0 = [Rm[r, i].mid() for r in range(d)]
    p0 = [Lm[i, cc].mid() for cc in range(d)]
    lam0 = E[i].mid()
    vq = verify_eigenpair(Ac, q0, lam0)
    if vq is None:
        return None
    q, lam = vq
    At = flint.acb_mat([[Ac[j, i2] for j in range(d)] for i2 in range(d)])   # A^T
    vp = verify_eigenpair(At, p0, lam0)
    if vp is None:
        return None
    p, lam_p = vp
    if not lam.overlaps(lam_p):
        return None
    w = lam.imag

    def lift(u):
        return [sum((flint.acb(V[i2, cc]) * u[cc] for cc in range(d)), flint.acb(0)) for i2 in range(net.n)]

    Vc = flint.acb_mat(V)
    VtV = flint.acb_mat(V.transpose() * V)

    def project(y):
        s = VtV.solve(Vc.transpose() * flint.acb_mat([[v] for v in y]))
        return [s[cc, 0] for cc in range(d)]

    # p here is the RIGHT eigenvector r of A^T for lambda, i.e. r^T A = lambda r^T.  Kuznetsov's
    # adjoint is conj(r), so <p_K, q> = sum r_i q_i (bilinear, NOT vdot) and the pairing in l1 is
    # sum (r_i/s) W_i with NO conjugation.  Conjugating here gives a basis-DEPENDENT answer and is
    # wrong; the two-basis agreement test that catches it is l1_two_basis.py (run in CI), not a
    # comment: see checks/design/l1_two_basis.py and its log.
    s = sum((p[i2] * q[i2] for i2 in range(d)), flint.acb(0))
    if not (excl0(s.real) or excl0(s.imag)):
        return None
    pk = [pi / s for pi in p]
    qb = [x.conjugate() for x in q]
    Bqq = project(net.B(lift(q), lift(q)))
    Bqqb = project(net.B(lift(q), lift(qb)))
    I = _eyec(d)
    M2 = flint.acb_mat([[(2 * flint.acb(0, 1) * w) * I[r, cc] - Ac[r, cc] for cc in range(d)] for r in range(d)])
    try:
        h11s = Ac.solve(flint.acb_mat([[v] for v in Bqqb]))
        h20s = M2.solve(flint.acb_mat([[v] for v in Bqq]))
    except Exception:
        return None
    h11 = [h11s[cc, 0] for cc in range(d)]
    h20 = [h20s[cc, 0] for cc in range(d)]
    t1 = project(net.B(lift(q), lift(h11)))
    t2 = project(net.B(lift(qb), lift(h20)))
    acc = sum((pk[i2] * (-2 * t1[i2] + t2[i2]) for i2 in range(d)), flint.acb(0))
    return dict(l1=acc.real / (2 * w), omega=w, Re_lambda=lam.real, lam=lam)


# ---------------------------------------------------------------- the Hopf point as one square system
def verify_hopf_point(net, ET, MT, FT, x0, D0, u0, w0, rad_rel=1e-13, tries=24):
    """Krawczyk on the augmented system whose solution IS the Hopf point.

    Unknowns (33 real): x in R^n (n = 13), the decoy total D, u = a + i b in C^d (d = 9), omega.
    Equations:
        V^T F(x) = 0                                  (d)
        (W x)_0..2 = (ET, MT, FT)                     (3)
        (W x)_3 - D = 0                               (1)
        A~ u - i omega S u = 0,  A~ = V^T J(x) V, S = V^T V      (2d real)
        c . u - 1 = 0                                 (2 real)
    With f exactly quadratic, d(J(x) v)/dx in direction delta is B(delta, v), so every block is
    available from Net.  A successful test encloses D*, omega and u simultaneously, at a point --
    no interval parameter -- so the l1 that follows is enclosed AT the Hopf point.

    Returns dict with the enclosures, or None.
    """
    n = net.n
    Vt = [[arb(c) for c in v] for v in net.V]
    d = len(net.V)
    Vcols = net.V                      # d vectors of length n

    def lift(u):                       # u complex length d -> length n
        return [sum((flint.acb(arb(Vcols[cc][i])) * u[cc] for cc in range(d)), flint.acb(0))
                for i in range(n)]

    def projR(y):                      # V^T y (no inverse), y length n -> length d
        return [sum((flint.acb(Vt[a][i]) * y[i] for i in range(n)), flint.acb(0)) for a in range(d)]

    Smat = [[sum(arb(Vcols[a][i]) * arb(Vcols[b2][i]) for i in range(n)) for b2 in range(d)]
            for a in range(d)]

    def unpack(z):
        x = z[:n]
        D = z[n]
        a = z[n + 1:n + 1 + d]
        b = z[n + 1 + d:n + 1 + 2 * d]
        w = z[n + 1 + 2 * d]
        return x, D, [flint.acb(a[i], b[i]) for i in range(d)], w

    c_fix = [flint.acb(u0[i].real, -u0[i].imag) for i in range(d)]    # conj(u0)

    def G(z):
        x, D, u, w = unpack(z)
        out = []
        f = net.F(x)
        out += [sum((Vt[a][i] * f[i] for i in range(n)), arb(0)) for a in range(d)]
        for a, tv in enumerate([arb(ET), arb(MT), arb(FT)]):
            out.append(sum((net.W[a][i] * x[i] for i in range(n)), arb(0)) - tv)
        out.append(sum((net.W[3][i] * x[i] for i in range(n)), arb(0)) - D)
        Jm = net.J(x)
        lu = lift(u)
        Jlu = [sum((flint.acb(Jm[i][j]) * lu[j] for j in range(n)), flint.acb(0)) for i in range(n)]
        g = projR(Jlu)
        Su = [sum((flint.acb(Smat[a][b2]) * u[b2] for b2 in range(d)), flint.acb(0)) for a in range(d)]
        g = [g[a] - flint.acb(0, 1) * w * Su[a] for a in range(d)]
        out += [gg.real for gg in g] + [gg.imag for gg in g]
        nz = sum((c_fix[i] * u[i] for i in range(d)), flint.acb(0)) - 1
        out += [nz.real, nz.imag]
        return out

    def Gp(z):
        x, D, u, w = unpack(z)
        N33 = n + 2 + 2 * d
        rows = [[arb(0)] * N33 for _ in range(N33)]
        Jm = net.J(x)
        # block 1: V^T F
        for a in range(d):
            for cc in range(n):
                rows[a][cc] = sum((Vt[a][i] * Jm[i][cc] for i in range(n)), arb(0))
        # block 2/3: totals
        for a in range(3):
            for cc in range(n):
                rows[d + a][cc] = arb(net.W[a][cc])
        for cc in range(n):
            rows[d + 3][cc] = arb(net.W[3][cc])
        rows[d + 3][n] = arb(-1)
        r0 = d + 4
        lu = lift(u)
        # d/dx of (A~ u - i w S u): V^T B(e_m, V u)
        for m in range(n):
            em = [flint.acb(1) if i == m else flint.acb(0) for i in range(n)]
            col = projR(net.B(em, lu))
            for a in range(d):
                rows[r0 + a][m] = col[a].real
                rows[r0 + d + a][m] = col[a].imag
        # d/du: M = A~ - i w S  (columns a_j then b_j, with d/db = i * d/da)
        Mc = []
        for j in range(d):
            ej = [flint.acb(1) if cc == j else flint.acb(0) for cc in range(d)]
            lej = lift(ej)
            Jlej = [sum((flint.acb(Jm[i][k]) * lej[k] for k in range(n)), flint.acb(0)) for i in range(n)]
            colj = projR(Jlej)
            colj = [colj[a] - flint.acb(0, 1) * w * flint.acb(Smat[a][j]) for a in range(d)]
            Mc.append(colj)
        for j in range(d):
            for a in range(d):
                mj = Mc[j][a]
                rows[r0 + a][n + 1 + j] = mj.real
                rows[r0 + d + a][n + 1 + j] = mj.imag
                imj = flint.acb(0, 1) * mj
                rows[r0 + a][n + 1 + d + j] = imj.real
                rows[r0 + d + a][n + 1 + d + j] = imj.imag
        # d/dw: -i S u
        Su = [sum((flint.acb(Smat[a][b2]) * u[b2] for b2 in range(d)), flint.acb(0)) for a in range(d)]
        for a in range(d):
            v = flint.acb(0, -1) * Su[a]
            rows[r0 + a][n + 1 + 2 * d] = v.real
            rows[r0 + d + a][n + 1 + 2 * d] = v.imag
        # normalisation
        rn = r0 + 2 * d
        for j in range(d):
            rows[rn][n + 1 + j] = c_fix[j].real
            rows[rn + 1][n + 1 + j] = c_fix[j].imag
            icj = flint.acb(0, 1) * c_fix[j]
            rows[rn][n + 1 + d + j] = icj.real
            rows[rn + 1][n + 1 + d + j] = icj.imag
        return rows

    N33 = n + 2 + 2 * d
    z = [arb(v) for v in x0] + [arb(D0)] + [arb(v.real) for v in u0] + [arb(v.imag) for v in u0] + [arb(w0)]
    for _ in range(60):
        g = G(z)
        try:
            dz = _mat(Gp(z)).solve(flint.arb_mat([[-v] for v in g]))
        except Exception:
            return None
        z = [(z[i] + dz[i, 0]).mid() for i in range(N33)]
    try:
        Y = _mat(Gp(z)).inv()
    except Exception:
        return None
    eye = _eye(N33)
    gm = G(z)
    Km = Y * flint.arb_mat([[-v] for v in gm])
    scale = max(float(abs(v.mid())) for v in z)
    seed = [abs(float(Km[i, 0].mid())) + float(Km[i, 0].rad()) + 1e-40 * scale for i in range(N33)]
    for t in range(tries):
        mult = 2.0 ** t
        box = [z[i] + flint.arb(0, mult * seed[i] + rad_rel * max(abs(float(z[i].mid())), 1e-9 * scale))
               for i in range(N33)]
        for _ in range(6):
            M = eye - Y * _mat(Gp(box))
            diff = [box[i] - z[i] for i in range(N33)]
            Kr = [z[i] + Km[i, 0] + sum((M[i, j] * diff[j] for j in range(N33)), arb(0))
                  for i in range(N33)]
            if all(_strict_in(Kr[i], box[i]) for i in range(N33)):
                if not positive_state(Kr[:n]):
                    return None          # assert positivity of the state
                return dict(x=Kr[:n], D=Kr[n], u=[flint.acb(Kr[n + 1 + i], Kr[n + 1 + d + i])
                                                  for i in range(d)], omega=Kr[n + 1 + 2 * d])
            box = [z[i] + (Kr[i] - z[i]) * arb(1.3) for i in range(N33)]
    return None


def l1_at_hopf(net, hp):
    """l1 from a verified Hopf point (output of verify_hopf_point).  Enclosure at the point itself."""
    xbox = hp['x']
    q = hp['u']
    w = hp['omega']
    A, V = reduced_jacobian(net, xbox)
    dd = A.nrows()
    Ac = flint.acb_mat(A)
    # left eigenvector, verified against the (now tight) ball matrix
    Amid = flint.acb_mat([[Ac[i, j].mid() for j in range(dd)] for i in range(dd)])
    E, Lm, Rm = Amid.eig(left=True, right=True, nonstop=True)
    want = float(w.mid())
    cand = [(i, lam) for i, lam in enumerate(E) if abs(float(lam.imag.mid()) - want) < 0.2 * want]
    if not cand:
        return None
    # the CLOSEST candidate, not the first 
    i = min(cand, key=lambda t: abs(float(t[1].imag.mid()) - want) + abs(float(t[1].real.mid())))[0]
    At = flint.acb_mat([[Ac[j, k] for j in range(dd)] for k in range(dd)])
    vp = verify_eigenpair(At, [Lm[i, cc].mid() for cc in range(dd)], E[i].mid())
    if vp is None:
        return None
    p, _lam = vp
    # the verified left eigenvalue MUST be the i*omega of this Hopf point, or the enclosure below would be a
    # certified enclosure of the wrong quantity.  Overlap of the two balls is not enough by itself: all eigenvalues
    # of the ball matrix are enclosed and certified simple (acb_mat.eig without nonstop raises otherwise), the
    # enclosures are checked pairwise disjoint, and the left eigenvalue and i*omega must meet the same enclosure
    # and no other.  Then, for every matrix in the ball, they are the same eigenvalue.
    sep = spectrum_separated(Ac, _lam, w)
    if not sep['ok']:
        return None
    # and the state the l1 is computed at must be a genuine (positive) concentration
    if not positive_state(xbox):
        return None

    def lift(u):
        return [sum((flint.acb(V[i2, cc]) * u[cc] for cc in range(dd)), flint.acb(0))
                for i2 in range(net.n)]

    Vc = flint.acb_mat(V)
    VtV = flint.acb_mat(V.transpose() * V)

    def project(y):
        s = VtV.solve(Vc.transpose() * flint.acb_mat([[v] for v in y]))
        return [s[cc, 0] for cc in range(dd)]

    s = sum((p[i2] * q[i2] for i2 in range(dd)), flint.acb(0))
    if not (excl0(s.real) or excl0(s.imag)):
        return None
    pk = [pi / s for pi in p]
    qb = [x.conjugate() for x in q]
    Bqq = project(net.B(lift(q), lift(q)))
    Bqqb = project(net.B(lift(q), lift(qb)))
    I = _eyec(dd)
    M2 = flint.acb_mat([[(2 * flint.acb(0, 1) * w) * I[r, cc] - Ac[r, cc] for cc in range(dd)]
                        for r in range(dd)])
    try:
        h11s = Ac.solve(flint.acb_mat([[v] for v in Bqqb]))
        h20s = M2.solve(flint.acb_mat([[v] for v in Bqq]))
    except Exception:
        return None
    h11 = [h11s[cc, 0] for cc in range(dd)]
    h20 = [h20s[cc, 0] for cc in range(dd)]
    t1 = project(net.B(lift(q), lift(h11)))
    t2 = project(net.B(lift(qb), lift(h20)))
    c2 = -2 if os.environ.get('PROP38_PLANT') != 'formula' else 2     # planted control: wrong sign of the h11 term
    acc = sum((pk[i2] * (c2 * t1[i2] + t2[i2]) for i2 in range(dd)), flint.acb(0))
    l1 = acc.real / (2 * w)
    # l1 scales with |q|^2 and q is normalised in basis coordinates; divided by the squared Euclidean norm of the
    # species-space eigenvector V q it no longer depends on the basis (the dynamics and V q are the same in any basis)
    Q = lift(q)
    nq2 = sum((x.real * x.real + x.imag * x.imag for x in Q), arb(0))
    return dict(l1=l1, l1_per_q2=l1 / nq2, omega=w, D_T=hp['D'], separation=sep)


def spectrum_separated(Ac, lam_p, w):
    """Certify that the eigenvalue lam_p (a verified eigenvalue of every matrix in the ball Ac) is i*omega."""
    d = Ac.nrows()
    try:
        E = Ac.eig()               # all d eigenvalues, certified simple and isolated (raises if it cannot)
    except Exception as e:
        return dict(ok=False, note='eigenvalues not certified simple: %r' % (e,))
    disjoint = all(not E[i].overlaps(E[j]) for i in range(d) for j in range(i + 1, d))
    iw = flint.acb(0, w)
    kp = [k for k in range(d) if E[k].overlaps(lam_p)]
    kw = [k for k in range(d) if E[k].overlaps(iw)]
    ok = bool(disjoint and len(kp) == 1 and kp == kw)
    gap = min(float(abs(E[i].mid() - E[j].mid())) for i in range(d) for j in range(i + 1, d))
    maxrad = max(max(float(E[i].real.rad()), float(E[i].imag.rad())) for i in range(d))
    return dict(ok=ok, disjoint=bool(disjoint), matched=kp, min_gap=gap, max_radius=maxrad)
