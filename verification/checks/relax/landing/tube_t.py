"""final phase of the validated fibre transport, in TIME, from the s-parametrised tube's checkpoint
(a ball |z - z~|_T <= r on the section s = s_k) to the certified Lyapunov basin of the landing equilibrium.
Approximate solution x~(t): Radau + cubic Hermite; defect bounded by exact polynomial composition of the quadratic f;
log-norm of J on the tube box in a Lyapunov-adapted norm; comparison r' = mu r + delta.  python3 -I tube_t.py A|B"""
import os as _os
_HERE = _os.path.dirname(_os.path.abspath(__file__))
_STUDY = _os.environ.get('STUDY_DIR', _os.path.join(_HERE, '..', '..', 'studies', 'certified-cycle'))
_CERT = _os.environ.get('CERT_JSON', _os.path.join(_STUDY, 'cert_manifold.json'))

import sys, os, json, time, numpy as np
sys.path.insert(0, _STUDY)
import fastsys, flint
from flint import arb, arb_mat
flint.ctx.prec = 128
import math
def fup(x): return math.nextafter(float(arb(x).upper()), math.inf)
def fdn(x): return math.nextafter(float(arb(x).lower()), -math.inf)
from scipy.integrate import solve_ivp
from scipy.linalg import solve_continuous_lyapunov
WHICH = sys.argv[1]; H0 = float(sys.argv[2]) if len(sys.argv) > 2 else 0.02
exec(open(_os.path.join(_HERE, 'frame_src.py')).read())
C = json.load(open(_CERT))
BA = json.load(open(_os.path.join(_HERE, 'basins.json')))
fd = [f for f in C['folds'] if (arb(f['u']) > 8) == (WHICH == 'A')][0]
Fr = build(fd); e, u, v, w, Bs = Fr['e'], Fr['u'], Fr['v'], Fr['w'], Fr['B']
bk = 'low target at u_A' if WHICH == 'A' else 'high target at u_B'
Pb = np.array(BA[bk]['P']); ysn = np.array(BA[bk]['ystar']); rmaxb = BA[bk]['rmax']*float(os.environ.get('FAULT_BASIN', '1'))
sys.path.insert(0, _HERE); import ckauth as _ckauth
ck = _ckauth.load(_os.path.join(_HERE, 'ckpt_%s.json') % WHICH)
_ckauth.check(ck, _ckauth.inputs([_CERT, _os.path.join(_HERE, 'localexit.json'), _os.path.join(_HERE, 'basins.json'), _os.path.join(_HERE, 'tube.py')], None),
              need_switch=True, compare_params=False)
k, r_s, nodes, Zn, Tf_ = ck['k'], ck['r'], ck['nodes'], ck['Zn'], ck['Tf']
A_ = lambda x: arb(float(x))
Ts = arb_mat([[A_(Tf_[i][j]) for j in range(5)] for i in range(5)]); Tsinv = Ts.inv()
sk = nodes[k]; zk = Zn[k]
# ---- initial x-box: x = e + s_k v + B (z~ + Ts^-1 beta), |beta| <= r_s
rows = [fup(arb(sum((Tsinv[i, j]*Tsinv[i, j] for j in range(5)), arb(0)).upper()).sqrt()) for i in range(5)]
Zb = [A_(zk[i]) + arb(0, fup(arb(r_s)*arb(rows[i]))) for i in range(5)]
X0 = [e[i] + arb(sk)*v[i] + sum((Bs[i, j]*Zb[j] for j in range(5)), arb(0)) for i in range(6)]
x0 = np.array([float(t.mid()) for t in X0])
print(WHICH, 'start at s =', sk, ' r_s =', r_s, ' x-box radii max %.3e' % max(float(t.rad()) for t in X0), flush=True)
um = float(u.mid())
def ev_b(t, x): d = x - ysn; return np.sqrt(d @ Pb @ d) - 0.25*rmaxb
ev_b.terminal = True
sol = solve_ivp(lambda t, x: fastsys.fast(list(x), um), (0, 5000), x0, method='Radau', rtol=1e-13, atol=1e-16,
                jac=lambda t, x: np.array(fastsys.jac(list(x), um), float), events=ev_b, dense_output=True)
Tend = sol.t[-1]; assert len(sol.t_events[0]) > 0
print(WHICH, 'time to basin', Tend, flush=True)
# ---- polynomial helpers
def padd(a, b):
    n = max(len(a), len(b)); return [(a[i] if i < len(a) else arb(0)) + (b[i] if i < len(b) else arb(0)) for i in range(n)]
def pmul(a, b):
    out = [arb(0)]*(len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): out[i + j] += x*y
    return out
def psc(c, a): return [c*x for x in a]
def pder(a): return [i*a[i] for i in range(1, len(a))] or [arb(0)]
K = list(fastsys.K); K[0] = K[0]*float(os.environ.get('FAULT_K0', '1'))
def f_poly(P):   # P: 6 polys (Mp,Mpp,ME,MpE,MppF,MpF) -> 6 polys of f
    Mp, Mpp, ME, MpE, MppF, MpF = P
    S = [arb(0)]
    for p in P: S = padd(S, p)
    M = padd([arb(85)/4 - u], psc(arb(-1), S)); Ev = padd([arb(16) - u], psc(arb(-1), padd(ME, MpE))); Fv = padd([arb(6)], psc(arb(-1), padd(MppF, MpF)))
    v1 = psc(arb(K[0]), pmul(M, Ev)); v2 = psc(arb(K[1]), ME); v3 = psc(arb(K[2]), pmul(Mp, Ev)); v4 = psc(arb(K[3]), MpE)
    v5 = psc(arb(K[4]), pmul(Mpp, Fv)); v6 = psc(arb(K[5]), MppF); v7 = psc(arb(K[6]), pmul(Mp, Fv)); v8 = psc(arb(K[7]), MpF)
    m = lambda a: psc(arb(-1), a)
    return [padd(padd(v2, m(v3)), padd(v6, m(v7))), padd(v4, m(v5)), padd(v1, m(v2)), padd(v3, m(v4)), padd(v5, m(v6)), padd(v7, m(v8))]
def herm_c(t0, t1, x0_, x1_, m0, m1):
    h = arb(t1) - arb(t0); P = []
    for i in range(6):
        c0, c1 = A_(x0_[i]), A_(m0[i]); d = (A_(x1_[i]) - c0)/h; m1_ = A_(m1[i])
        P.append([c0, c1, (3*d - 2*c1 - m1_)/h, (-2*d + c1 + m1_)/(h*h)])
    return P
def peval(p, I):
    acc = arb(0)
    for c in reversed(p): acc = acc*I + c
    return acc
def bound(p, h):
    b = abs(p[0])
    for j in range(1, len(p)): b += abs(p[j])*h**j
    return arb(b.upper())
def norm_T(T, vec):
    y = T*arb_mat([[t] for t in vec]); s2 = sum((y[i, 0]*y[i, 0] for i in range(6)), arb(0)); return arb(s2.upper()).sqrt()
I6 = arb_mat([[arb(1) if i == j else arb(0) for j in range(6)] for i in range(6)])
def mu_T(T, Tinv, J):
    M = T*J*Tinv
    Sm = np.array([[float(((M[i, j] + M[j, i])/2).mid()) for j in range(6)] for i in range(6)])
    rad = 0.0
    for i in range(6):
        for j in range(6):
            x = (M[i, j] + M[j, i])/2; assert x.is_finite()
            rad += arb(abs(x - arb(float(x.mid()))).upper())**2
    rad = arb(rad.upper()).sqrt()
    Sa = arb_mat([[arb(Sm[i, j]) for j in range(6)] for i in range(6)])
    c = np.linalg.eigvalsh(Sm).max(); c = c + 1e-9*max(1, abs(c))
    for _ in range(40):
        Mx = arb(c)*I6 - Sa
        if all(arb_mat([[Mx[i, j] for j in range(kk)] for i in range(kk)]).det() > 0 for kk in range(1, 7)): break
        c += 1e-6*max(1, abs(c))
    else: raise AssertionError
    return fup(arb(c) + rad)
def make_T(Pf):
    Tf = np.linalg.cholesky(Pf).T; T = arb_mat([[A_(Tf[i, j]) for j in range(6)] for i in range(6)]); return T, T.inv()
def switch_factor(Tn, To_inv):
    M = Tn*To_inv; G_ = M.transpose()*M
    Gm = np.array([[float(G_[i, j].mid()) for j in range(6)] for i in range(6)]); c2 = np.linalg.eigvalsh(Gm).max()*1.0001 + 1e-30
    Mx = arb(c2)*I6 - G_
    assert all(arb_mat([[Mx[i, j] for j in range(kk)] for i in range(kk)]).det() > 0 for kk in range(1, 7))
    return fup(arb(c2).sqrt())
def lyap_T(xx):
    Jm = np.array(fastsys.jac(list(xx), um), float)
    mr = np.linalg.eigvals(Jm).real.max(); alpha = max(0.0, mr + 0.05*abs(mr) + 0.01)   # shift if not Hurwitz
    Js = Jm - alpha*np.eye(6)
    Pn = solve_continuous_lyapunov(Js.T, -np.eye(6)); return make_T((Pn + Pn.T)/2)
# ---- initial radius in the first norm
T, Tinv = lyap_T(x0)
r = fup(norm_T(T, [X0[i] - A_(x0[i]) for i in range(6)]))
print(WHICH, 'initial r (T-norm) %.3e' % r, flush=True)
tn = list(np.arange(0, Tend, H0)) + [Tend]
xn = [sol.sol(t) for t in tn]; xn[0] = x0
dn = [np.array(fastsys.fast(list(x), um)) for x in xn]
def refine(j):
    tm = (tn[j] + tn[j + 1])/2; xm = sol.sol(tm); tn.insert(j + 1, tm); xn.insert(j + 1, xm); dn.insert(j + 1, np.array(fastsys.fast(list(xm), um)))
j = 0; nref = 0; maxr = r; t0c = time.time()
while j < len(tn) - 1:
    if j % 4 == 0 and j > 0:
        cand = lyap_T(xn[j])
        if cand is not None:
            Tn, Tni = cand; Iv = arb(tn[j]).union(arb(tn[j + 1]))
            P_ = herm_c(tn[j], tn[j + 1], xn[j], xn[j + 1], dn[j], dn[j + 1]); Xc = [peval(p, Iv - arb(tn[j])) for p in P_]
            Jc = arb_mat(fastsys.jac(Xc, u))
            if mu_T(Tn, Tni, Jc) < mu_T(T, Tinv, Jc):
                c = switch_factor(Tn, Tinv); r = fup(arb(r)*arb(c)); T, Tinv = Tn, Tni
    t0_, t1_ = tn[j], tn[j + 1]; h = t1_ - t0_
    P_ = herm_c(t0_, t1_, xn[j], xn[j + 1], dn[j], dn[j + 1])
    fp = f_poly(P_)
    q = [padd(pder(P_[i]), psc(arb(-1), fp[i])) for i in range(6)]
    hb = arb(h)
    delta = fup(norm_T(T, [arb(0, fup(bound(q[i], hb))) for i in range(6)]))
    Iv = arb(0).union(hb)
    Xc = [peval(p, Iv) for p in P_]
    Tir = [fup(arb(sum((Tinv[i, l]*Tinv[i, l] for l in range(6)), arb(0)).upper()).sqrt()) for i in range(6)]
    R = 1.05*r + 1e-30
    for it in range(8):
        Xb = [Xc[i] + arb(0, fup(arb(R)*arb(Tir[i]))) for i in range(6)]
        mu = mu_T(T, Tinv, arb_mat(fastsys.jac(Xb, u)))
        hA = arb(t1_) - arb(t0_); muA = arb(mu)
        r1 = fup(arb(r)*(muA*hA).exp() + arb(delta)*(muA*hA).expm1()/muA) if mu != 0 else fup(arb(r) + arb(delta)*hA)
        if max(r, r1) <= R: break
        R = 1.05*max(r, r1)
    else:
        refine(j); nref += 1; continue
    if mu*h > 0.05 and h > 1e-7:
        refine(j); nref += 1; continue
    r = r1; maxr = max(maxr, r)
    if j % 500 == 0 or j == len(tn) - 2:
        print('  t=%.3f r=%.3e mu=%.3e delta=%.2e refinements=%d (%.0fs)' % (t1_, r, mu, delta, nref, time.time() - t0c), flush=True)
    j += 1
# ---- end box in the certified basin?
Xe = [A_(xn[-1][i]) + arb(0, fup(arb(r)*arb(Tir[i]))) for i in range(6)]
ys_a = [A_(t) + arb(0, 1e-15) for t in ysn]
d = arb_mat([[Xe[i] - ys_a[i]] for i in range(6)]); Pa = arb_mat([[A_(t) for t in row] for row in Pb])
Vb = (d.transpose()*Pa*d)[0, 0]
inside = bool(Vb < arb(rmaxb*float(os.environ.get('FAULT_ENDBASIN', '1')))**2)
print(WHICH, 'END t=%.3f r=%.3e (max %.3e)  V(end box) <= %.3e  basin level %.3e  INSIDE: %s' % (tn[-1], r, maxr, float(Vb.upper()), rmaxb**2, inside), flush=True)
json.dump(dict(which=WHICH, s_switch=sk, r_s=r_s, T_time=tn[-1], r_end=r, r_max=maxr, inside=inside, steps=len(tn) - 1, refinements=nref),
          open(_os.path.join(_HERE, 'tube_t_%s%s.json') % (WHICH, os.environ.get('TAG', '')), 'w'))
