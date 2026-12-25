"""Computer-assisted proof of an attracting periodic orbit of the full slow-fast system (DFC + slow inert decoy on
MpE, 7 dimensions after the four conservation laws) at an explicit eps, by validated transport of a section disc
around the whole loop.

Method (all bounds in Arb ball arithmetic, outward rounding; abort on any inconclusive check):
 * The loop is split into phases. In phase k the state is written x = Q_k (sigma, z), Q_k an orthogonal float matrix
   whose first column is the unit flow direction at the start of the phase; sigma = a_k.x is the independent
   variable (certified strictly increasing along every enclosed trajectory: a_k.f > 0 on each tube box) and
   dz/dsigma = F(sigma, z) = L_k f(x) / (a_k.f(x)),  (a_k; L_k) = Q_k^{-1}.
 * Tube: approximate solution z~(sigma) = cubic Hermite interpolant through numerical nodes; defect
   delta = sup |T(z~' - F)| bounded by exact polynomial composition (f is quadratic); logarithmic norm mu of D_zF on
   the tube box in a norm |T.| (T from the eigenvectors / Lyapunov equation of D_zF at a node, switched with
   certified factors); comparison r' <= mu r + delta.  Every true trajectory from the start disc stays in the tube.
 * Phase switch: the trajectory crosses the next phase's start hyperplane a'.x = c exactly once in
   [sigma*-Delta, sigma*+Delta]; with alpha1 = |a' Q_z T^-1|, alpha2 = |T' L' Q_z T^-1|, m = inf a'.x', S = sup
   |T' L' x'| over the tube boxes:  r_new <= (alpha2 + S alpha1/m) r(sigma*) + (terms from rounding the new centre).
   The same factor (times exp(mu+ Delta)) bounds the Lipschitz constant of the transition map.
 * Return: the last switch maps into the phase-0 frame and section {a_0.x = sigma_0}.  If the image disc lies in the
   start disc B, the Poincare map P: B -> B has a fixed point (Brouwer); if the accumulated linear factor
   C = exp(sum mu h + sum log switch factors) < 1, P is a contraction on B: the periodic orbit through B is unique,
   and its nontrivial Floquet multipliers have modulus <= C.  The period is enclosed by summing h/(a.f) over the
   tube boxes plus the switch-time corrections.

Nodes of the approximate solution come from a high-precision Taylor integrator (hptaylor.py); this keeps the
defect, and hence the tube radius, far below the level at which the radius would feed back into the log-norm bound
near the folds.  The proof does not depend on how the nodes were obtained.
python3 -I vorbit_hp.py EPS [R0] [COS]   (needs orbit_EPS.npz from orbit_num.py; resumes from its checkpoint)"""
import os, sys, json, time, math, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
STUDY = HERE
DATA = os.environ.get('ORBIT_DATA', os.path.join(os.path.dirname(os.path.dirname(HERE)), 'out', 'orbit')); os.makedirs(DATA, exist_ok=True)
sys.path.insert(0, STUDY)
import fastsys, flint
from flint import arb, arb_mat
from scipy.integrate import solve_ivp
from scipy.linalg import solve_continuous_lyapunov
from fractions import Fraction
flint.ctx.prec = 160
EPS_S = sys.argv[1]; EPSF = float(EPS_S)
EPSA = arb(Fraction(EPS_S).numerator)/arb(Fraction(EPS_S).denominator)   # exact rational eps, as a ball
R0 = float(sys.argv[2]) if len(sys.argv) > 2 else 1e-6
COS = float(sys.argv[3]) if len(sys.argv) > 3 else 0.7
DS = float(os.environ.get('DS', '2e-4'))          # initial node spacing in arc length
DT = float(os.environ.get('DT', '0.05'))          # ... and in time
SW = int(os.environ.get('SW', '8'))
TLIM = float(os.environ.get('TLIM', '3300'))
TAG = os.environ.get('TAG', '')
def fup(x): return math.nextafter(float(arb(x).upper()), math.inf)
def fdn(x): return math.nextafter(float(arb(x).lower()), -math.inf)
A_ = lambda x: x if isinstance(x, arb) else arb(float(x))
KON, KOFF, ZT = arb(1)/148, arb(1)/74, arb(16)
KONf, KOFFf = 1/148, 1/74
# ---------------------------------------------------------------- float system
def rhs(t, Y):
    f, du = fastsys.full(list(Y[:6]), Y[6], EPSF); return np.array(f + [du])
def jac7f(Y):
    y, u = list(Y[:6]), Y[6]
    J = np.zeros((7, 7)); J[:6, :6] = np.array(fastsys.jac(y, u), float); J[:6, 6] = np.array(fastsys.dfdu(y, u), float)
    wy = np.zeros(6); wy[3] = KONf*(16 - u); wu = -KONf*y[3] - KOFFf
    J[3, :6] -= EPSF*wy; J[3, 6] -= EPSF*wu; J[6, :6] = EPSF*wy; J[6, 6] = EPSF*wu
    return J
# ---------------------------------------------------------------- arb system (generic: works on arb balls)
def f_arb(x):
    y, u = x[:6], x[6]
    f = fastsys.fast(y, u)
    w = KON*y[3]*(ZT - u) - KOFF*u
    f = list(f); f[3] = f[3] - EPSA*w
    return f + [EPSA*w]
def jac_arb(x):
    y, u = x[:6], x[6]
    Jf = fastsys.jac(y, u); du = fastsys.dfdu(y, u)
    J = [[Jf[i][j] for j in range(6)] + [du[i]] for i in range(6)] + [[arb(0)]*7]
    wy = [arb(0)]*6; wy[3] = KON*(ZT - u); wu = -KON*y[3] - KOFF
    for j in range(6): J[3][j] = J[3][j] - EPSA*wy[j]; J[6][j] = EPSA*wy[j]
    J[3][6] = J[3][6] - EPSA*wu; J[6][6] = EPSA*wu
    return arb_mat([[J[i][j] if isinstance(J[i][j], arb) else arb(J[i][j]) for j in range(7)] for i in range(7)])
# polynomial arithmetic in tau (lists of arb coefficients)
def padd(a, b):
    n = max(len(a), len(b)); return [(a[i] if i < len(a) else arb(0)) + (b[i] if i < len(b) else arb(0)) for i in range(n)]
def pmul(a, b):
    out = [arb(0)]*(len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): out[i + j] += x*y
    return out
def psc(c, a): return [c*x for x in a]
def pder(a): return [i*a[i] for i in range(1, len(a))] or [arb(0)]
def f_poly(Pp):
    """f applied to 7 polynomials (Mp,Mpp,ME,MpE,MppF,MpF,u) -> 7 polynomials (exact composition, f quadratic)."""
    Mp, Mpp, ME, MpE, MppF, MpF, U = Pp
    K = [arb(k) for k in fastsys.K]
    S = [arb(0)]
    for p in Pp[:6]: S = padd(S, p)
    m1 = lambda a: psc(arb(-1), a)
    M = padd(padd([arb(85)/4], m1(U)), m1(S)); Ev = padd(padd([arb(16)], m1(U)), m1(padd(ME, MpE))); Fv = padd([arb(6)], m1(padd(MppF, MpF)))
    v1 = psc(K[0], pmul(M, Ev)); v2 = psc(K[1], ME); v3 = psc(K[2], pmul(Mp, Ev)); v4 = psc(K[3], MpE)
    v5 = psc(K[4], pmul(Mpp, Fv)); v6 = psc(K[5], MppF); v7 = psc(K[6], pmul(Mp, Fv)); v8 = psc(K[7], MpF)
    w = padd(psc(KON, pmul(MpE, padd([ZT], m1(U)))), psc(-KOFF, U))
    ew = psc(EPSA, w)
    return [padd(padd(v2, m1(v3)), padd(v6, m1(v7))), padd(v4, m1(v5)), padd(v1, m1(v2)), padd(padd(v3, m1(v4)), m1(ew)),
            padd(v5, m1(v6)), padd(v7, m1(v8)), ew]
def bound(p, h):
    b = abs(p[0])
    for j in range(1, len(p)): b += abs(p[j])*h**j
    return arb(b.upper())
def peval(p, I):
    acc = arb(0)
    for c in reversed(p): acc = acc*I + c
    return acc
I6 = arb_mat([[arb(1) if i == j else arb(0) for j in range(6)] for i in range(6)])
def col(v): return arb_mat([[t] for t in v])
def norm2v(vec):
    s2 = sum((t*t for t in vec), arb(0)); return arb(s2.upper()).sqrt()
def opnorm(M):
    """rigorous upper bound of the spectral norm of an arb matrix: sqrt(lambda_max(M^T M)) verified by Sylvester."""
    G_ = M.transpose()*M; n = G_.nrows()
    Gm = np.array([[float(G_[i, j].mid()) for j in range(n)] for i in range(n)])
    c2 = np.linalg.eigvalsh(Gm).max()*1.0001 + 1e-300
    In = arb_mat([[arb(1) if i == j else arb(0) for j in range(n)] for i in range(n)])
    for _ in range(60):
        Mx = arb(c2)*In - G_
        if all(arb_mat([[Mx[i, j] for j in range(kk)] for i in range(kk)]).det() > 0 for kk in range(1, n + 1)): return fup(arb(c2).sqrt())
        c2 = c2*1.01 + 1e-300
    raise AssertionError('opnorm')
def mu_T(T, Tinv, D):
    M = T*D*Tinv; n = M.nrows()
    Sm = np.array([[float(((M[i, j] + M[j, i])/2).mid()) for j in range(n)] for i in range(n)])
    rad = arb(0)
    for i in range(n):
        for j in range(n):
            x = (M[i, j] + M[j, i])/2
            if not x.is_finite(): raise AssertionError('nan in mu')
            rad += arb(abs(x - arb(float(x.mid()))).upper())**2
    rad = arb(rad.upper()).sqrt()
    Sa = arb_mat([[arb(Sm[i, j]) for j in range(n)] for i in range(n)])
    c = np.linalg.eigvalsh(Sm).max(); sc = max(1.0, np.abs(Sm).max()); inc = 1e-12*sc + 1e-9*abs(c)
    In = arb_mat([[arb(1) if i == j else arb(0) for j in range(n)] for i in range(n)])
    for _ in range(80):
        cc = c + inc
        Mx = arb(cc)*In - Sa
        if all(arb_mat([[Mx[i, j] for j in range(kk)] for i in range(kk)]).det() > 0 for kk in range(1, n + 1)): c = cc; break
        inc *= 2
    else: raise AssertionError('lambda_max verification')
    return fup(arb(c) + rad)
def make_T_eig(Dm):
    ev, V = np.linalg.eig(Dm); cols = []; used = set()
    for i in np.argsort(ev.real):
        if i in used: continue
        if abs(ev[i].imag) < 1e-12*max(1, abs(ev[i])):
            c_ = np.real(V[:, i]); cols.append(c_/np.linalg.norm(c_)); used.add(i)
        else:
            j = [j for j in range(len(ev)) if j not in used and j != i and abs(ev[j] - np.conj(ev[i])) < 1e-9*max(1, abs(ev[i]))][0]
            p, q = np.real(V[:, i]), np.imag(V[:, i]); nn = np.linalg.norm(np.concatenate([p, q]))
            cols += [p/nn, q/nn]; used |= {i, j}
    Tf = np.linalg.inv(np.column_stack(cols)); Tf = Tf/np.linalg.svd(Tf, compute_uv=False).min()
    T = arb_mat([[A_(Tf[i, j]) for j in range(6)] for i in range(6)]); return T, T.inv(), Tf
def make_T_lyap(Dm):
    re = np.linalg.eigvals(Dm).real.max(); sh = max(0.0, re + 1e-2*abs(re) + 1e-9)
    Pn = solve_continuous_lyapunov((Dm - sh*np.eye(6)).T, -np.eye(6)); Pn = (Pn + Pn.T)/2
    Tf = np.linalg.cholesky(Pn).T; Tf = Tf/np.linalg.svd(Tf, compute_uv=False).min()
    T = arb_mat([[A_(Tf[i, j]) for j in range(6)] for i in range(6)]); return T, T.inv(), Tf
def rowsn(Tinv): return [fup(arb(sum((Tinv[i, j]**2 for j in range(6)), arb(0)).upper()).sqrt()) for i in range(6)]
# ---------------------------------------------------------------- numerical orbit with dense output
OD = np.load(os.path.join(DATA, 'orbit_%s.npz' % EPS_S), allow_pickle=False)
x0n, PER = OD['x0'], float(OD['T'])
sol = solve_ivp(rhs, (0, PER*1.02), x0n, method='Radau', rtol=1e-13, atol=1e-15, jac=lambda t, Y: jac7f(Y), dense_output=True)
tg = OD['t']; Yg = OD['y']
sys.path.insert(0, HERE)
from hptaylor import HPOrbit
HP = HPOrbit(x0n, Fraction(EPS_S).numerator, Fraction(EPS_S).denominator)
_tc = time.time(); HP.advance_to(PER*1.02); print('high-precision Taylor nodes: %d steps (%.0fs)' % (len(HP.ts), time.time() - _tc), flush=True)
fl = np.array([rhs(0, Yg[:, i]) for i in range(Yg.shape[1])]).T
# phase boundaries (times) by turning of the flow direction
bt = [0.0]; ell = fl[:, 0]/np.linalg.norm(fl[:, 0])
for i in range(Yg.shape[1]):
    th = fl[:, i]/np.linalg.norm(fl[:, i])
    if th @ ell < COS: bt.append(tg[i]); ell = th
bt.append(PER)
NPH = len(bt) - 1
print('eps', EPS_S, 'period (numerical)', PER, 'phases', NPH, flush=True)
def frame_at(t):
    f = rhs(0, sol.sol(t)); l = f/np.linalg.norm(f)
    Q = np.linalg.qr(np.column_stack([l, np.eye(7)[:, :6]]))[0]
    if Q[:, 0] @ l < 0: Q = -Q
    Q[:, 0] = l
    Qa = arb_mat([[A_(Q[i, j]) for j in range(7)] for i in range(7)]); Qi = Qa.inv()
    Qif = np.linalg.inv(Q)
    return dict(Q=Q, Qa=Qa, Qi=Qi, Qif=Qif, a=[Qi[0, j] for j in range(7)], L=arb_mat([[Qi[i, j] for j in range(7)] for i in range(1, 7)]),
                Qz=arb_mat([[Qa[i, j] for j in range(1, 7)] for i in range(7)]), af=Qif[0], Lf=Qif[1:])
def node_at_t(Fm, t):
    """node on the high-precision orbit at the section value sigma = float(a.x(t)) (Newton in t, in arb)."""
    a, L = Fm['a'], Fm['L']
    x, f = HP.at(t)
    sv = float(sum((a[j]*x[j] for j in range(7)), arb(0)).mid())
    ta = arb(t)
    for _ in range(4):
        x, f = HP.at(ta)
        ax = sum((a[j]*x[j] for j in range(7)), arb(0)); af = sum((a[j]*f[j] for j in range(7)), arb(0))
        ta = (ta + (arb(sv) - ax)/af).mid()
    x, f = HP.at(ta)
    af = sum((a[j]*f[j] for j in range(7)), arb(0))
    z = [sum((L[i, j]*x[j] for j in range(7)), arb(0)).mid() for i in range(6)]
    m = [(sum((L[i, j]*f[j] for j in range(7)), arb(0))/af).mid() for i in range(6)]
    return dict(t=float(ta.mid()), s=sv, z=z, m=m, zf=np.array([float(v) for v in z]))
def t_of_sigma(Fm, s, ta, tb):
    for _ in range(60):
        tm = (ta + tb)/2
        if Fm['af'] @ sol.sol(tm) < s: ta = tm
        else: tb = tm
    return (ta + tb)/2
# ---------------------------------------------------------------- one validated tube step
def step(Fm, T, Tinv, rows, n0, n1, r):
    s0, s1 = n0['s'], n1['s']; h = s1 - s0; hA = arb(s1) - arb(s0)
    assert h > 0
    Pz = []
    for i in range(6):
        c0, c1 = A_(n0['z'][i]), A_(n0['m'][i]); d = (A_(n1['z'][i]) - c0)/hA; m1_ = A_(n1['m'][i])
        Pz.append([c0, c1, (3*d - 2*c1 - m1_)/hA, (-2*d + c1 + m1_)/(hA*hA)])
    # x(tau) = Q (s0 + tau, z(tau))
    Q = Fm['Qa']
    Xp = []
    for i in range(7):
        p = [Q[i, 0]*arb(s0), Q[i, 0]]
        for j in range(6): p = padd(p, psc(Q[i, j + 1], Pz[j]))
        Xp.append(p)
    fp = f_poly(Xp)
    a, L = Fm['a'], Fm['L']
    den = [arb(0)]
    for j in range(7): den = padd(den, psc(a[j], fp[j]))
    num = []
    for i in range(6):
        acc = [arb(0)]
        for j in range(7): acc = padd(acc, psc(L[i, j], fp[j]))
        num.append(acc)
    def rng(p):    # enclosure of p(tau) on [0,h]: c0 +- sum_{j>=1} |c_j| h^j (tight for short steps)
        b = arb(0)
        for jj in range(1, len(p)): b += abs(p[jj])*hA**jj
        return p[0] + arb(0, fup(b))
    denI = rng(den)
    if not (denI > 0): return None, 'den'
    q = [padd(pmul(pder(Pz[i]), den), psc(arb(-1), num[i])) for i in range(6)]
    qv = T*col([arb(0, fup(bound(q[i], hA))) for i in range(6)])
    delta = fup(norm2v([qv[i, 0] for i in range(6)])/denI.lower())
    Xc = [rng(p) for p in Xp]                       # range of x~ over the step
    fc = [rng(p) for p in fp]                       # range of f(x~) over the step (exact composition)
    numc = [rng(p) for p in num]
    QzTi = Fm['Qz']*Tinv
    R = 1.05*r + 1e-30
    for it in range(8):
        # x = x~ + e,  e = Q_z T^-1 beta, |beta| <= R ;  f(x) = f(x~) + J(xi) e  (mean value, J on the box)
        eb = [arb(0, fup(arb(R)*arb(fup(norm2v([QzTi[i, l] for l in range(6)]))))) for i in range(7)]
        X = [Xc[i] + eb[i] for i in range(7)]
        J = jac_arb(X)
        JQT = J*QzTi
        jrow = [fup(norm2v([JQT[i, l] for l in range(6)])) for i in range(7)]
        fX = [fc[i] + arb(0, fup(arb(jrow[i])*arb(R))) for i in range(7)]
        aJQT = [sum((a[l]*JQT[l, j2] for l in range(7)), arb(0)) for j2 in range(6)]
        dn = denI + arb(0, fup(norm2v(aJQT)*arb(R)))
        if not (dn > 0): return None, 'denbox'
        LJQT = L*JQT
        Lf = [numc[i] + arb(0, fup(norm2v([LJQT[i, l] for l in range(6)])*arb(R))) for i in range(6)]
        JQ = J*Fm['Qz']
        aJQ = arb_mat([[sum((a[l]*JQ[l, j2] for l in range(7)), arb(0)) for j2 in range(6)]])
        D = (L*JQ)*(arb(1)/dn) - (col(Lf)*aJQ)*(arb(1)/(dn*dn))
        try: mu = mu_T(T, Tinv, D)
        except AssertionError: return None, 'mu'
        muA = arb(mu)
        r1 = fup(arb(r)*(muA*hA).exp() + arb(delta)*(muA*hA).expm1()/muA) if mu != 0 else fup(arb(r) + arb(delta)*hA)
        if max(r, r1) <= R: break
        R = 1.05*max(r, r1)
    else: return None, 'tube'
    return dict(r1=r1, R=R, mu=mu, delta=delta, h=h, hA=hA, X=X, fX=fX, dn=dn, D=D, tI=hA/dn), 'ok'
# ---------------------------------------------------------------- switch between frames
def do_switch(prev, Fn, Tn, c, zc):
    """trajectories of the previous phase's tube cross {an.x = c} exactly once near sigma*; return
    (new radius around zc in |Tn .|, Lipschitz factor of the transition, time-correction half-width)."""
    an, Ln = Fn['a'], Fn['L']; xs = prev['x']
    eps_c = arb(abs(sum((an[j]*xs[j] for j in range(7)), arb(0)) - arb(c)).upper())
    TQ = Tn*Ln
    alpha1 = opnorm(arb_mat([[sum((an[l]*prev['Qz'][l, j] for l in range(7)), arb(0)) for j in range(6)]])*prev['Tinv'])
    alpha2 = opnorm(TQ*prev['Qz']*prev['Tinv'])
    mlo = None; Shi = 0.0; muplus = 0.0
    for rec in prev['recs']:
        pass
    for rec in prev['recs']:
        xp = [fx/rec['dn'] for fx in rec['fX']]
        mv = sum((an[j]*xp[j] for j in range(7)), arb(0))
        mlo = float(mv.lower()) if mlo is None else min(mlo, float(mv.lower()))
        sv = TQ*col(xp); Shi = max(Shi, float(norm2v([sv[i, 0] for i in range(6)]).upper()))
    assert mlo is not None and mlo > 0, 'next hyperplane not transversal on the tube'
    mA = arb(fdn(arb(mlo))); ShiA = arb(math.nextafter(Shi, math.inf))
    Delta = fup((arb(alpha1)*arb(prev['r']) + eps_c)/mA)
    assert Delta <= prev['dmax'], 'crossing window not covered by the tube (Delta=%g, covered %g)' % (Delta, prev['dmax'])
    # AUDIT PATCH: steps meeting the window [ss-Delta, ss+Delta]; two-sided growth rate in the norm of sigma*; inf a.f there
    ss_ = prev['ss']; win = [rc for rc in prev['recs'] if rc['s1'] >= ss_ - Delta and rc['s0'] <= ss_ + Delta]
    assert win and all(rc['Tidx'] == prev['Tidx'] for rc in win), 'window steps use a different norm'
    muplus = max(max(rc['mu'], rc['mum']) for rc in win); muplus = max(muplus, 0.0)
    dnlo = min(fdn(rc['dn']) for rc in win); assert dnlo > 0
    cv = TQ*col(xs); zv = Tn*col([A_(t) for t in zc])
    cen_err = norm2v([cv[i, 0] - zv[i, 0] for i in range(6)])
    fac = arb(alpha2) + ShiA*arb(alpha1)/mA
    rn = fup(fac*arb(prev['r']) + ShiA*eps_c/mA + cen_err)
    lin = fac*(arb(max(muplus, 0.0))*arb(Delta)).exp()
    info = dict(alpha1=alpha1, alpha2=alpha2, m=float(mA), S=Shi, Delta=Delta, eps_c=float(eps_c.upper()), cen_err=float(cen_err.upper()),
                factor=float(fac.upper()), r_in=prev['r'], r_out=rn)
    return rn, lin, arb(0, fup(arb(Delta)/arb(dnlo))), info
# ---------------------------------------------------------------- checkpoints (exact: arb midpoints as man*2^exp)
def ser(a):
    m = a.mid(); man, ex = m.man_exp() if m != 0 else (0, 0)
    return (int(man), int(ex), float(a.rad().upper()) if a.rad() != 0 else 0.0)
def des(t):
    man, ex, rd = t
    x = arb(man)*arb(2)**ex if man != 0 else arb(0)
    return x + arb(0, rd) if rd else x
def Tser(T): return [[float(T[i, j].mid()) for j in range(T.ncols())] for i in range(T.nrows())]
def Tdes(Tf): T = arb_mat([[A_(x) for x in row] for row in Tf]); return T, T.inv()
CKP = os.path.join(DATA, 'vorbit_hp_%s%s.ckpt.json' % (EPS_S, TAG))
import hashlib
def _canon(x):
    if isinstance(x, dict): return {str(k): _canon(v) for k, v in sorted(x.items(), key=lambda kv: str(kv[0]))}
    if isinstance(x, (list, tuple)): return [_canon(t) for t in x]
    if isinstance(x, float): return repr(x)
    return x if isinstance(x, (int, str, bool)) or x is None else repr(x)
def _canon_keep(x):     # JSON-ready copy: tuples -> lists, floats kept as floats (exact round trip)
    if isinstance(x, dict): return {str(k): _canon_keep(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)): return [_canon_keep(t) for t in x]
    if isinstance(x, np.floating): return float(x)
    if isinstance(x, np.integer): return int(x)
    return x if isinstance(x, (int, str, bool, float)) or x is None else repr(x)
def payload_sha(st): return hashlib.sha256(json.dumps(_canon({k: v for k, v in st.items() if k not in ('auth', 'payload_sha')}), sort_keys=True).encode()).hexdigest()
# inputs a checkpoint depends on: this script, the numerical orbit data it reads, and every run parameter
AUTH_FILES = [os.path.abspath(__file__)] + sorted(os.path.join(DATA, f) for f in os.listdir(DATA) if f.startswith('orbit_') and f.endswith('.npz'))
def run_auth():
    files = {os.path.basename(f): hashlib.sha256(open(f, 'rb').read()).hexdigest() for f in AUTH_FILES}
    params = dict(argv=[a for a in sys.argv[1:] if a != 'fresh'], env={k: os.environ.get(k) for k in ('DTOL', 'DTOL_LATE', 'DT_LATE_T', 'DT_LATE_END', 'DREL', 'HMIN', 'HMU', 'HHOR', 'COS', 'TAG')})
    return dict(files=files, params=params)
# ---------------------------------------------------------------- run the loop
OUT = dict(eps=EPS_S, R0=R0, COS=COS, phases=[], switches=[])
t_clock = time.time()
Fm0 = frame_at(0.0)
logC = arb(0); Tsum = arb(0); PREV = None
DTOL = float(os.environ.get('DTOL', '1e-11'))
# a bound DTOL_LATE on the defect rate itself for DT_LATE_T <= t <= DT_LATE_END (the end of the lower slow arc, fold B and the jump), where the
# log-norm bound accumulates positive growth and the tube radius has to enter the jump small
DTOL_LATE = float(os.environ.get('DTOL_LATE', str(DTOL))); DT_LATE_T = float(os.environ.get('DT_LATE_T', '1e300')); DT_LATE_END = float(os.environ.get('DT_LATE_END', '1e300'))
DREL = float(os.environ.get('DREL', '0.1'))   # in that window the defect rate is kept below DREL*max(|mu|,1)*r
HMIN = float(os.environ.get('HMIN', '1e-6'))
DBG = os.environ.get('DBG', '0') == '1'
HMU = float(os.environ.get('HMU', '2e-3'))
HHOR = float(os.environ.get('HHOR', '1e-2'))
KSTOP = int(os.environ.get('KSTOP', '-1'))   # quick partial check: stop after phase KSTOP (no return step, no theorem)
K0 = 0
if os.path.exists(CKP) and 'fresh' not in sys.argv:
    st = json.load(open(CKP))          # checkpoints are JSON (guarded by payload hash and run authentication)
    assert st.get('payload_sha') == payload_sha(st), 'GUARD: checkpoint payload does not match its hash (edited or corrupted)'
    assert st.get('auth') == run_auth(), 'GUARD: checkpoint was written by a different script, orbit data or parameters'
    print('resuming from checkpoint sha256 %s' % st['payload_sha'], flush=True)
    K0 = st['k_next']; logC = des(st['logC']); Tsum = des(st['Tsum']); OUT = st['OUT']
    T0, T0inv = Tdes(st['T0']); z0c = [des(t) for t in st['z0c']]; s0sec = st['s0sec']
    P_ = st['PREV']; Fq = frame_at(bt[K0 - 1])
    PREV = dict(x=[des(t) for t in P_['x']], r=P_['r'], Tinv=Tdes(P_['T'])[1], Qz=Fq['Qz'], dmax=P_['dmax'],
                ss=P_['ss'], Tidx=P_['Tidx'], recs=[dict(fX=[des(t) for t in rc['fX']], dn=des(rc['dn']), mu=rc['mu'], mum=rc['mum'], Tidx=rc['Tidx'], s0=rc['s0'], s1=rc['s1']) for rc in P_['recs']])
    print('resumed at phase', K0, 'logC', float(logC.upper()), flush=True)
for k in range(K0, NPH):
    ta, tb = bt[k], bt[k + 1]
    Fm = Fm0 if k == 0 else frame_at(ta)
    nxt = bt[k + 2] - bt[k + 1] if k + 2 <= NPH else bt[1] - bt[0]
    tover = tb + 0.03*nxt
    tt = [ta]; last = sol.sol(ta)
    for i in range(len(tg)):
        if ta < tg[i] < tb and (np.linalg.norm(Yg[:, i] - last) >= DS or tg[i] - tt[-1] >= DT): tt.append(tg[i]); last = Yg[:, i]
    tt.append(tb)
    for dtv in (1e-4, 3e-4, 1e-3, 3e-3): tt.append(tb + dtv)       # short overlap: covers the crossing window
    nodes = [node_at_t(Fm, t) for t in tt]
    jstar = tt.index(tb)
    def Dfloat(nd):
        x = Fm['Q'] @ np.concatenate([[nd['s']], nd['zf']]); f = rhs(0, x); J = jac7f(x); den = Fm['af'] @ f
        Qz = Fm['Q'][:, 1:]
        return (Fm['Lf'] @ J @ Qz)/den - np.outer(Fm['Lf'] @ f, Fm['af'] @ J @ Qz)/den**2
    try: T, Tinv, Tf = make_T_eig(Dfloat(nodes[0]))
    except Exception: T, Tinv, Tf = make_T_lyap(Dfloat(nodes[0]))
    if k == 0:
        T0, T0inv = T, Tinv; r = R0; z0c = nodes[0]['z']; s0sec = nodes[0]['s']
    else:
        r, lin, tcorr, info = do_switch(PREV, Fm, T, nodes[0]['s'], nodes[0]['z'])
        logC += lin.log(); Tsum += tcorr; OUT['switches'].append(info)
        print('  switch into phase %d: %s' % (k, ' '.join('%s=%.3e' % (kk, vv) for kk, vv in info.items())), flush=True)
    rows = rowsn(Tinv)
    j = 0; nref = 0; recs = []; logmu = arb(0); rmax = r; sw = None; Tidx = 0
    while j < len(nodes) - 1:
        if time.time() - t_clock > TLIM: raise SystemExit('time limit at phase %d node %d/%d' % (k, j, len(nodes) - 1))
        if j % SW == 0 and 0 < j < jstar:
            Dm = Dfloat(nodes[j]); cands = []
            for mk in (make_T_eig, make_T_lyap):
                try: cands.append(mk(Dm))
                except Exception: pass
            rec0, st0 = step(Fm, T, Tinv, rows, nodes[j], nodes[j + 1], r)
            if rec0 is not None:
                Hs = max(nodes[min(j + SW, len(nodes) - 1)]['s'] - nodes[j]['s'], HHOR)
                best = (rec0['mu']*Hs, None)
                for (Tc, Tci, _) in cands:
                    try: c_ = opnorm(Tc*Tinv); mc = mu_T(Tc, Tci, rec0['D'])
                    except AssertionError: continue
                    sc = mc*Hs + math.log(c_)
                    if sc < best[0] - 1e-3: best = (sc, (Tc, Tci, c_))
                if best[1] is not None:
                    Tc, Tci, c_ = best[1]; r = fup(arb(r)*arb(c_)); T, Tinv = Tc, Tci; rows = rowsn(Tinv); logC += arb(c_).log(); Tidx += 1
        rec, st = step(Fm, T, Tinv, rows, nodes[j], nodes[j + 1], r)
        Tfm = np.array([[float(T[i, l].mid()) for l in range(6)] for i in range(6)])
        Mf = Tfm @ Dfloat(nodes[j]) @ np.linalg.inv(Tfm); muf = np.linalg.eigvalsh((Mf + Mf.T)/2).max()
        bad = rec is None or rec['mu']*rec['h'] > 0.3 or rec['delta']*rec['h'] > max(DTOL, 0.02*R0) or (rec is not None and DT_LATE_T <= nodes[j]['t'] <= DT_LATE_END and rec['delta'] > max(DTOL_LATE, DREL*max(abs(rec['mu']), 1.0)*r)) or (rec['mu'] > muf + 0.3*abs(muf) + 2 and nodes[j + 1]['t'] - nodes[j]['t'] > HMU)
        if bad and DBG and nref % 200 == 0:
            print('    refine j=%d t=%.6f h_t=%.2e st=%s mu=%s muf=%.3e delta=%s r=%.2e' % (j, nodes[j]['t'], nodes[j+1]['t']-nodes[j]['t'], st, rec and '%.3e' % rec['mu'], muf, rec and '%.2e' % rec['delta'], r), flush=True)
        if bad and nodes[j + 1]['t'] - nodes[j]['t'] > HMIN:
            tm = (nodes[j]['t'] + nodes[j + 1]['t'])/2
            nodes.insert(j + 1, node_at_t(Fm, tm)); nref += 1
            if j + 1 <= jstar: jstar += 1
            continue
        if rec is None: raise SystemExit('step failed at phase %d node %d (%s)' % (k, j, st))
        if j < jstar:
            logC += arb(rec['mu'])*rec['hA']; logmu += arb(rec['mu'])*rec['hA']; Tsum += rec['tI']
        r = rec['r1']; rmax = max(rmax, r)
        if j + 1 == jstar: sw = dict(r=r, Tinv=Tinv, T=T, Tidx=Tidx)
        if j >= jstar - 40: recs.append(dict(fX=rec['fX'], dn=rec['dn'], mu=rec['mu'], mum=mu_T(T, Tinv, -rec['D']), Tidx=Tidx, s0=nodes[j]['s'], s1=nodes[j + 1]['s']))
        j += 1
        if j % 2000 == 0: print('   phase %d t=%.2f node %d/%d r=%.3e mu=%.2e delta=%.2e logC=%.2f (%.0fs)' % (k, nodes[j]['t'], j, len(nodes) - 1, r, rec['mu'], rec['delta'], float(logC.mid()), time.time() - t_clock), flush=True)
    ss = nodes[jstar]['s']
    xs = [Fm['Qa'][i, 0]*arb(ss) + sum((Fm['Qa'][i, l + 1]*A_(nodes[jstar]['z'][l]) for l in range(6)), arb(0)) for i in range(7)]
    dmax = min(fdn(arb(max(rc['s1'] for rc in recs)) - arb(ss)), fdn(arb(ss) - arb(min(rc['s0'] for rc in recs))))   # outward (downward) rounding
    PREV = dict(x=xs, r=sw['r'], Tinv=sw['Tinv'], Qz=Fm['Qz'], recs=recs, dmax=dmax, ss=ss, Tidx=sw['Tidx'])
    print(' phase %d done: nodes %d refinements %d  int mu %.3f  r(sigma*) %.3e  max r %.3e  logC %.3f (%.0fs)' % (k, len(nodes) - 1, nref, float(logmu.upper()), sw['r'], rmax, float(logC.upper()), time.time() - t_clock), flush=True)
    OUT['phases'].append(dict(k=k, t=[ta, tb], nodes=len(nodes) - 1, refinements=nref, int_mu=float(logmu.upper()), r_switch=sw['r'], r_max=rmax))
    ck = dict(k_next=k + 1, logC=ser(logC), Tsum=ser(Tsum), OUT=OUT, T0=Tser(T0), z0c=[ser(t) for t in z0c], s0sec=s0sec,
              PREV=dict(x=[ser(t) for t in xs], r=sw['r'], T=Tser(sw['T']), dmax=dmax, ss=ss, Tidx=sw['Tidx'],
                        recs=[dict(fX=[ser(t) for t in rc['fX']], dn=ser(rc['dn']), mu=rc['mu'], mum=rc['mum'], Tidx=rc['Tidx'], s0=rc['s0'], s1=rc['s1']) for rc in recs]))
    ck = json.loads(json.dumps(_canon_keep(ck)))     # the JSON form is what is hashed and stored
    ck['auth'] = run_auth(); ck['payload_sha'] = payload_sha(ck)
    json.dump(_canon_keep(ck), open(CKP, 'w'))
    print('   checkpoint sha256 %s' % ck['payload_sha'], flush=True)
    if KSTOP >= 0 and k >= KSTOP:
        print('KSTOP: stopped after phase %d (partial check only)' % k, flush=True); sys.exit(0)
    if time.time() - t_clock > TLIM*0.5 and k < NPH - 1:
        print('CHECKPOINT after phase %d (resume with the same command)' % k, flush=True); sys.exit(3)
# ---------------------------------------------------------------- return to the section
r_ret, lin, tcorr, info = do_switch(PREV, Fm0, T0, s0sec, z0c)
logC += lin.log(); Tsum += tcorr; OUT['switches'].append(info)
C = logC.exp()
inside = r_ret <= R0*(1 - 1e-9)
OUT.update(dict(r_return=r_ret, inside=bool(inside), logC_upper=float(logC.upper()), C_upper=float(C.upper()),
                contraction=bool(C < 1), period=[float(Tsum.lower()), float(Tsum.upper())], runtime_s=time.time() - t_clock))
print('RETURN: image disc radius %.3e  (start disc %.3e)  P(B) in B: %s' % (r_ret, R0, inside))
print('Lipschitz bound of the Poincare map: C <= %.3e (log %.2f)  contraction: %s' % (float(C.upper()), float(logC.upper()), bool(C < 1)))
print('period in [%.6f, %.6f]   (numerical %.6f)' % (float(Tsum.lower()), float(Tsum.upper()), PER))
json.dump(OUT, open(os.path.join(DATA, 'vorbit_hp_%s%s.json' % (EPS_S, TAG)), 'w'), indent=1, default=str)
if not (inside and bool(C < 1)):
    print('FAILED: the self-map or contraction check did not pass', flush=True); sys.exit(1)
print('CERTIFIED', flush=True)
