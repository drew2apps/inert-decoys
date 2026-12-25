"""validated transport of the certified exit disc to the certified target basin (Arb), with the fold
coordinate s = w*.(x-e) as the independent variable (s is strictly monotone along the tube: certified box by box).
  x = e + s v* + B* z,   dz/ds = F(s,z) = L f(x) / (w*.f(x))           (exact frame of localexit.py)
A posteriori tube: approximate z~(s) (Radau, piecewise cubic Hermite), defect delta = z~' - F(s,z~) bounded on each
step by a mean-value form, logarithmic norm mu_T(D_zF) bounded on the tube box (Gershgorin on the symmetrised
T D T^{-1}), comparison r' = mu r + delta.  At the end the box must lie in the certified Lyapunov basin of the target.
python3 -I tube.py A|B"""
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
WHICH = sys.argv[1]
STEPC = float(sys.argv[2]) if len(sys.argv) > 2 else 2e-3
VERB = len(sys.argv) > 5
EIG = True
MUREF = float(os.environ.get("MUREF", "0"))
RFLOOR = float(os.environ.get("RFLOOR", "1e-9"))
GROW = float(os.environ.get("GROW", "1.05"))
SCORE = os.environ.get('SCORE', '0') == '1'
EIGC = os.environ.get('EIGC', '0') == '1'
HOR = float(os.environ.get("HOR", "0.05")) if True else 0
SW = int(sys.argv[3]) if len(sys.argv) > 3 else 50
exec(open(_os.path.join(_HERE, 'frame_src.py')).read())     # defines build(fold_record) -> frame dict
C = json.load(open(_CERT))
LE = json.load(open(_os.path.join(_HERE, 'localexit.json')))
BA = json.load(open(_os.path.join(_HERE, 'basins.json')))
fd = [f for f in C['folds'] if (arb(f['u']) > 8) == (WHICH == 'A')][0]
Fr = build(fd)
e, u, v, w, Bs, L, P5n = Fr['e'], Fr['u'], Fr['v'], Fr['w'], Fr['B'], Fr['L'], Fr['P5n']
lek = [k for k in LE if k.startswith(WHICH)][0]; sig, sg, discP = LE[lek]['sigma'], LE[lek]['sgn'], LE[lek]['discP']
SIGF = float(sys.argv[4]) if len(sys.argv) > 4 else 0.5
assert 0 < SIGF <= 1, 'GUARD: SIGF must lie in (0, 1]: the local-exit certificate covers sigma\' <= sigma only'
sig = sig*SIGF; discP = fup(arb(LE[lek]['kappa_up'])*arb(sig)**2)   # rigorous disc kappa*sigma'^2     # local-exit certificate holds for any smaller sigma
bk = 'low target at u_A' if WHICH == 'A' else 'high target at u_B'
Pb = np.array(BA[bk]['P']); ysn = np.array(BA[bk]['ystar']); rmaxb = BA[bk]['rmax']
# ---------- float versions for the approximate solution
em = np.array([float(t.mid()) for t in e]); vm = np.array([float(t.mid()) for t in v]); wm = np.array([float(t.mid()) for t in w])
Bm = np.array([[float(Bs[i, j].mid()) for j in range(5)] for i in range(6)]); Lm = np.array([[float(L[i, j].mid()) for j in range(6)] for i in range(5)])
um = float(u.mid())
def Ff(s, z):
    x = em + s*vm + Bm @ z; f = np.array(fastsys.fast(list(x), um)); return (Lm @ f)/(wm @ f)
def basin_val(s, z):
    x = em + s*vm + Bm @ z; d = x - ysn; return np.sqrt(d @ Pb @ d)
ev = lambda s, z: basin_val(s, z) - 0.3*rmaxb; ev.terminal = True
# ---------- arb machinery
def A_(x): return arb(float(x))
def xof(S, Z): return [e[i] + S*v[i] + sum((Bs[i, j]*Z[j] for j in range(5)), arb(0)) for i in range(6)]
# exact polynomial form of f(e + s v + B z) (f quadratic, f(e) = 0):  f = Je(s v + B z) + Q(s v + B z, s v + B z)
Je = arb_mat(fastsys.jac(e, u))
_fe = fastsys.fast(e, u); assert all(t.contains(0) and t.rad() < 1e-20 for t in _fe), 'GUARD: f(e) != 0 (not an equilibrium)'
Gs = {k_: [arb(t) for t in G[k_]] for k_ in G}
gB = {k_: [sum((Gs[k_][i]*Bs[i, j] for i in range(6)), arb(0)) for j in range(5)] for k_ in G}
gv = {k_: sum((Gs[k_][i]*v[i] for i in range(6)), arb(0)) for k_ in G}
def proj(vec6):   # (L vec, w.vec)
    c = arb_mat([[t] for t in vec6]); Lc = L*c
    return [Lc[i, 0] for i in range(5)], sum((w[i]*vec6[i] for i in range(6)), arb(0))
Jv = Je*arb_mat([[t] for t in v]); Lcs, wcs = proj([Jv[i, 0] for i in range(6)])
assert all(t.contains(0) and t.rad() < 1e-15 for t in Lcs + [wcs]), 'GUARD: J v != 0 (not a fold)'
JB = Je*Bs; LJB = L*JB; Az = [[LJB[i, j] for j in range(5)] for i in range(5)]
wCz = [sum((w[i]*JB[i, j] for i in range(6)), arb(0)) for j in range(5)]
assert all(t.contains(0) for t in wCz), 'GUARD: w* J != 0 (not a fold)'
qvv = [arb(0)]*6
for kk, a_, b_, st in FLUX: qvv = [qvv[i] + arb(kk)*gv[a_]*gv[b_]*st[i] for i in range(6)]
Lqvv, aqq = proj(qvv)
LMv = [[arb(0)]*5 for _ in range(5)]; wMv = [arb(0)]*5
LH = [[[arb(0)]*5 for _ in range(5)] for _ in range(5)]; wH = [[arb(0)]*5 for _ in range(5)]
for kk, a_, b_, st in FLUX:
    Lst, wst = proj([arb(t) for t in st]); K_ = arb(kk)
    mv = [K_*(gv[a_]*gB[b_][j] + gv[b_]*gB[a_][j]) for j in range(5)]
    hm = [[K_*(gB[a_][i]*gB[b_][j] + gB[a_][j]*gB[b_][i])/2 for j in range(5)] for i in range(5)]
    for i in range(5):
        for j in range(5):
            LMv[i][j] += Lst[i]*mv[j]
            for l in range(5): LH[i][j][l] += Lst[i]*hm[j][l]
    for j in range(5):
        wMv[j] += wst*mv[j]
        for l in range(5): wH[j][l] += wst*hm[j][l]
LAST = {}
def F_and_D(S, Z, need_s=False):
    lin = lambda M, z: [sum((M[i][j]*z[j] for j in range(5)), arb(0)) for i in range(len(M))]
    LHz = [lin(LH[i], Z) for i in range(5)]               # LH_i z
    wHz = lin(wH, Z)
    num = [Lcs[i]*S + sum((Az[i][j]*Z[j] for j in range(5)), arb(0)) + (S*S)*Lqvv[i] + S*sum((LMv[i][j]*Z[j] for j in range(5)), arb(0))
           + sum((Z[j]*LHz[i][j] for j in range(5)), arb(0)) for i in range(5)]
    den = wcs*S + sum((wCz[j]*Z[j] for j in range(5)), arb(0)) + aqq*(S*S) + S*sum((wMv[j]*Z[j] for j in range(5)), arb(0)) \
          + sum((Z[j]*wHz[j] for j in range(5)), arb(0))
    dnum = [[Az[i][j] + S*LMv[i][j] + 2*LHz[i][j] for j in range(5)] for i in range(5)]
    dden = [wCz[j] + S*wMv[j] + 2*wHz[j] for j in range(5)]
    D = arb_mat([[dnum[i][j]/den - num[i]*dden[j]/(den*den) for j in range(5)] for i in range(5)])
    LAST['dnum'] = arb_mat(dnum); LAST['dden'] = dden; LAST['num'] = num
    F = [num[i]/den for i in range(5)]
    Fs = None
    if need_s:
        snum = [Lcs[i] + 2*S*Lqvv[i] + sum((LMv[i][j]*Z[j] for j in range(5)), arb(0)) for i in range(5)]
        sden = wcs + 2*aqq*S + sum((wMv[j]*Z[j] for j in range(5)), arb(0))
        Fs = [snum[i]/den - num[i]*sden/(den*den) for i in range(5)]
    return F, D, den, Fs
def herm(S, s0, s1, z0, z1, m0, m1):
    """exact cubic Hermite interpolant in monomial form in tau = s - s0 (coefficients as tight arb balls)"""
    h = arb(s1) - arb(s0); tau = S - arb(s0)
    Z, Zp, Zpp = [], [], []
    for i in range(5):
        c0, c1 = A_(z0[i]), A_(m0[i]); d = (A_(z1[i]) - c0)/h; m1_ = A_(m1[i])
        c2 = (3*d - 2*c1 - m1_)/h; c3 = (-2*d + c1 + m1_)/h**2
        Z.append(c0 + tau*(c1 + tau*(c2 + tau*c3))); Zp.append(c1 + tau*(2*c2 + 3*c3*tau)); Zpp.append(2*c2 + 6*c3*tau)
    return Z, Zp, Zpp

def padd(a, b):
    n = max(len(a), len(b)); return [(a[i] if i < len(a) else arb(0)) + (b[i] if i < len(b) else arb(0)) for i in range(n)]
def pmul(a, b):
    out = [arb(0)]*(len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): out[i + j] += x*y
    return out
def pscal(c, a): return [c*x for x in a]
def pder(a): return [i*a[i] for i in range(1, len(a))] or [arb(0)]
def hermite_coeffs(s0, s1, z0, z1, m0, m1):
    h = arb(s1) - arb(s0); P = []
    for i in range(5):
        c0, c1 = A_(z0[i]), A_(m0[i]); d = (A_(z1[i]) - c0)/h; m1_ = A_(m1[i])
        P.append([c0, c1, (3*d - 2*c1 - m1_)/h, (-2*d + c1 + m1_)/h**2])
    return P
def defect_bound(s0, s1, Pz):
    """rigorous sup_{tau in [0,h]} |T (z~' - F(s,z~))| using exact polynomial composition in tau = s - s0."""
    sp_ = [arb(s0), arb(1) if s1 > s0 else arb(1)]
    num = []
    for i in range(5):
        acc = pscal(Lcs[i], sp_)
        for j in range(5): acc = padd(acc, pscal(Az[i][j], Pz[j]))
        acc = padd(acc, pscal(Lqvv[i], pmul(sp_, sp_)))
        lz = [arb(0)]
        for j in range(5): lz = padd(lz, pscal(LMv[i][j], Pz[j]))
        acc = padd(acc, pmul(sp_, lz))
        for j in range(5):
            for l in range(5): acc = padd(acc, pscal(LH[i][j][l], pmul(Pz[j], Pz[l])))
        num.append(acc)
    den = pscal(wcs, sp_)
    for j in range(5): den = padd(den, pscal(wCz[j], Pz[j]))
    den = padd(den, pscal(aqq, pmul(sp_, sp_)))
    lz = [arb(0)]
    for j in range(5): lz = padd(lz, pscal(wMv[j], Pz[j]))
    den = padd(den, pmul(sp_, lz))
    for j in range(5):
        for l in range(5): den = padd(den, pscal(wH[j][l], pmul(Pz[j], Pz[l])))
    h = abs(arb(s1) - arb(s0))
    H = arb(0).union(arb(s1) - arb(s0))
    def bound(p):   # sup over tau in H of |p(tau)|, by |p(0)| + sum_{j>=1} |c_j| h^j
        b = abs(p[0])
        for j in range(1, len(p)): b += abs(p[j])*h**j
        return arb(b.upper())
    def evalI(p):
        acc = arb(0)
        for c in reversed(p): acc = acc*H + c
        return acc
    denI = evalI(den)
    assert not denI.contains(0)
    vec = []
    for i in range(5):
        q = padd(pmul(pder(Pz[i]), den), pscal(arb(-1), num[i]))
        vec.append(arb(0, fup(bound(q))))
    return norm_T(T, vec)/abs(denI).lower()

def norm_T(T, vec):
    y = T*arb_mat([[t] for t in vec]); s2 = sum((y[i, 0]*y[i, 0] for i in range(5)), arb(0)); return arb(s2.upper()).sqrt()
def mu_T(T, Tinv, D):
    """rigorous upper bound of the log-norm mu_T(D) = lambda_max(sym(T D T^-1)) for an interval matrix D:
    lambda_max(Smid) (verified by Sylvester on c I - Smid) + Frobenius norm of the radius part."""
    M = T*D*Tinv
    Sm = np.array([[float(((M[i, j] + M[j, i])/2).mid()) for j in range(5)] for i in range(5)])
    rad = 0.0
    for i in range(5):
        for j in range(5):
            x = (M[i, j] + M[j, i])/2
            if not x.is_finite(): raise AssertionError('nan in mu')
            rad += arb(abs(x - arb(float(x.mid()))).upper())**2
    rad = arb(rad.upper()).sqrt()
    Sa = arb_mat([[arb(Sm[i, j]) for j in range(5)] for i in range(5)])
    lm = np.linalg.eigvalsh(Sm).max(); c = lm + 1e-9*max(1.0, abs(lm))
    for _ in range(40):
        Mx = arb(c)*arb_mat([[arb(1) if i == j else arb(0) for j in range(5)] for i in range(5)]) - Sa
        if all(arb_mat([[Mx[i, j] for j in range(k)] for i in range(k)]).det() > 0 for k in range(1, 6)): break
        c = c + 1e-6*max(1.0, abs(c))
    else: raise AssertionError('lambda_max verification')
    return fup(arb(c) + rad)
def make_T(Pf):
    Tf = np.linalg.cholesky(Pf).T                    # P = T^T T
    T = arb_mat([[A_(Tf[i, j]) for j in range(5)] for i in range(5)]); return T, T.inv(), Tf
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
    Vr = np.column_stack(cols); Tf = np.linalg.inv(Vr)
    T = arb_mat([[A_(Tf[i, j]) for j in range(5)] for i in range(5)]); return T, T.inv(), Tf
def switch_factor(Tn, To_inv):
    M = Tn*To_inv; G_ = M.transpose()*M
    Gm = np.array([[float(G_[i, j].mid()) for j in range(5)] for i in range(5)]); c2 = np.linalg.eigvalsh(Gm).max()*1.0001 + 1e-30
    I5 = arb_mat([[arb(1) if i == j else arb(0) for j in range(5)] for i in range(5)])
    Mx = arb(c2)*I5 - G_
    ok = all(arb_mat([[Mx[i, j] for j in range(k)] for i in range(k)]).det() > 0 for k in range(1, 6))
    assert ok; return fup(arb(c2).sqrt())
Rows = lambda Tinv: [fup(arb(sum((Tinv[i, j]**2 for j in range(5)), arb(0)).upper()).sqrt()) for i in range(5)]
# approximate solution: Radau in s on the polynomial (s,z) form of F with float coefficients (no cancellation from e)
fm = lambda x: float(x.mid())
Lcs_f = np.array([fm(t) for t in Lcs]); Az_f = np.array([[fm(t) for t in r_] for r_ in Az]); Lqvv_f = np.array([fm(t) for t in Lqvv])
LMv_f = np.array([[fm(t) for t in r_] for r_ in LMv]); LH_f = np.array([[[fm(t) for t in r2] for r2 in r1] for r1 in LH])
wcs_f = fm(wcs); wCz_f = np.array([fm(t) for t in wCz]); a_f = fm(aqq); wMv_f = np.array([fm(t) for t in wMv]); wH_f = np.array([[fm(t) for t in r_] for r_ in wH])
def Fp(sv, z):
    num = Lcs_f*sv + Az_f @ z + sv**2*Lqvv_f + sv*(LMv_f @ z) + np.einsum('ijl,j,l->i', LH_f, z, z)
    den = wcs_f*sv + wCz_f @ z + a_f*sv**2 + sv*(wMv_f @ z) + z @ wH_f @ z
    return num/den
def Fp_jac(sv, z):
    num = Lcs_f*sv + Az_f @ z + sv**2*Lqvv_f + sv*(LMv_f @ z) + np.einsum('ijl,j,l->i', LH_f, z, z)
    den = wcs_f*sv + wCz_f @ z + a_f*sv**2 + sv*(wMv_f @ z) + z @ wH_f @ z
    dnum = Az_f + sv*LMv_f + 2*np.einsum('ijl,l->ij', LH_f, z); dden = wCz_f + sv*wMv_f + 2*wH_f @ z
    return dnum/den - np.outer(num, dden)/(den*den)
z0n = np.zeros(5)
for _ in range(50):
    sv = sg*sig
    num = Lcs_f*sv + Az_f @ z0n + sv**2*Lqvv_f + sv*(LMv_f @ z0n) + np.einsum('ijl,j,l->i', LH_f, z0n, z0n)
    dnum = Az_f + sv*LMv_f + 2*np.einsum('ijl,l->ij', LH_f, z0n)
    z0n = z0n - np.linalg.solve(dnum, num)
# basin test in s,z
def basin_sz(sv, z): x = em + sv*vm + Bm @ z; d = x - ysn; return np.sqrt(d @ Pb @ d) - 0.3*rmaxb
basin_sz.terminal = True
sols = solve_ivp(Fp, (sg*sig, sg*30), z0n, method='Radau', rtol=1e-13, atol=1e-20, jac=Fp_jac, events=basin_sz, dense_output=True)
s_end = sols.t[-1]; assert len(sols.t_events[0]) > 0
print(WHICH, 'approx solution (s-Radau):', sols.t.size, 'steps; s from', sg*sig, 'to', s_end, flush=True)
nodes = [sg*sig]; hstep = STEPC*abs(sig)
while abs(nodes[-1]) < abs(s_end):
    hstep = min(hstep*1.3, STEPC*abs(nodes[-1]))
    nodes.append(nodes[-1] + sg*hstep)
nodes[-1] = s_end
Zn = [sols.sol(sv) for sv in nodes]; Zn[0] = z0n
Dn = [Fp(sv, z) for sv, z in zip(nodes, Zn)]
print(WHICH, 'steps', len(nodes) - 1, flush=True)
T, Tinv, Tf = make_T(P5n)
# start norm vs local-exit norm: (1+1e-9) P5 - T^T T positive definite (Sylvester), so |z|_T <= (1+1e-9)^(1/2)|z|_P
assert np.array_equal(np.array(LE[lek]['P5']), np.array(P5n)), 'GUARD: tube frame differs from the local-exit frame'
_Pa = arb_mat([[arb(float(x)) for x in row] for row in LE[lek]['P5']])
_Mc = arb(1 + 1e-9)*_Pa - T.transpose()*T
assert all(arb_mat([[_Mc[i_, j_] for j_ in range(kk)] for i_ in range(kk)]).det() > 0 for kk in range(1, 6)), 'GUARD: start norm does not dominate the exit-disc norm'
r = fup(arb(discP)*arb(1 + 1e-9) + norm_T(T, [A_(t) for t in z0n]))   # disc (centre 0) inside ball around z~(sigma)
print(WHICH, 'start radius', r, ' disc', discP, flush=True)
rows = Rows(Tinv)
t0 = time.time(); log = []; maxr = r; mus = []
import os
CK = _os.path.join(_HERE, 'ckpt_%s.json') % WHICH
sys.path.insert(0, _HERE); import ckauth as _ckauth
_AUTH = _ckauth.inputs([_CERT, _os.path.join(_HERE, 'localexit.json'), _os.path.join(_HERE, 'basins.json'), _os.path.abspath(__file__)],
                       dict(fold=WHICH, SIGF=SIGF, STEPC=STEPC))
k = 0; nref = 0
if 'resume' in sys.argv and os.path.exists(CK):
    st_ = _ckauth.load(CK)
    _ckauth.check(st_, _AUTH)
    k, nref, r, maxr, nodes, Zn, Dn, Tf_ = st_['k'], st_['nref'], st_['r'], st_['maxr'], st_['nodes'], st_['Zn'], st_['Dn'], st_['Tf']
    T = arb_mat([[A_(Tf_[i][j]) for j in range(5)] for i in range(5)]); Tinv = T.inv(); rows = Rows(Tinv)
    print('resumed at k', k, 's', nodes[k], 'r', r, flush=True)
def save_ck(switched=False):
    Tf_ = [[float(T[i, j].mid()) for j in range(5)] for i in range(5)]
    # T entries are exact floats (constructed from floats), so mid() is exact
    _ckauth.dump(_ckauth.seal(dict(k=k, nref=nref, r=r, maxr=maxr, nodes=nodes, Zn=Zn, Dn=Dn, Tf=Tf_), _AUTH, switched), CK)
TLIM = float(os.environ.get('TLIM', '520'))
SSTOP = float(os.environ.get('SSTOP', '1e9'))
def refine(k):
    sm = (nodes[k] + nodes[k + 1])/2; zm = sols.sol(sm)
    nodes.insert(k + 1, sm); Zn.insert(k + 1, zm); Dn.insert(k + 1, Fp(sm, zm))
while k < len(nodes) - 1:
    if abs(nodes[k]) >= SSTOP:
        save_ck(switched=True); print('SWITCH to time phase at k', k, 's', nodes[k], 'r', r, 'max r', maxr, 'refinements', nref, flush=True); sys.exit(0)
    if time.time() - t0 > TLIM:
        save_ck(); print('CHECKPOINT at k', k, 's', nodes[k], 'r', r, flush=True); sys.exit(3)
    s0, s1 = nodes[k], nodes[k + 1]
    if k % SW == 0 and k > 0:
        # new norm adapted to the local D_zF at the node (if Hurwitz), else keep
        _, Dk, _, _ = F_and_D(A_(s0), [A_(t) for t in Zn[k]])
        Dm = np.array([[float(Dk[i, j].mid()) for j in range(5)] for i in range(5)])
        if True:
            cands = []
            if EIGC:
                try: cands.append(make_T_eig(Dm if sg > 0 else -Dm))
                except Exception: pass
            try:
                Dl = Dm if sg > 0 else -Dm
                if np.all(np.linalg.eigvals(Dl).real < 0):
                    Pn = solve_continuous_lyapunov(Dl.T, -np.eye(5)); Pn = (Pn + Pn.T)/2; cands.append(make_T(Pn))
            except Exception: pass
            Sc = arb(s0).union(arb(s1)); Zc, _, _ = herm(Sc, s0, s1, Zn[k], Zn[k + 1], Dn[k], Dn[k + 1])
            _, Dc, _, _ = F_and_D(Sc, Zc)
            best_c = None; hor = HOR*abs(s0)
            cands.append((T, Tinv, None))
            for (Tc, Tci, _) in cands:
                try:
                    mc = mu_T(Tc, Tci, Dc if sg > 0 else -Dc)
                    cc = 1.0 if Tc is T else switch_factor(Tc, Tinv)
                except AssertionError: continue
                score = mc*hor + np.log(cc) if SCORE else mc
                if best_c is None or score < best_c[3]: best_c = (mc, Tc, Tci, score, cc)
            if best_c is None: best_c = (float('inf'), T, Tinv, 0.0, 1.0)
            Tn, Tninv = best_c[1], best_c[2]
            c = best_c[4]
            mu_old = mus[-1] if mus else 0
            # accept if it does not hurt: compare mu in the new norm
            mu_new = best_c[0]
            if VERB and k % 600 == 0 and abs(s0) > 1: print('   switch? k', k, 'mu_old', mu_old, 'mu_new', mu_new, 'c', c)
            if Tn is not T:
                r = fup(arb(r)*arb(c)); T, Tinv = Tn, Tninv; rows = Rows(Tinv)
    S = arb(s0).union(arb(s1))
    Z, Zp, Zpp = herm(S, s0, s1, Zn[k], Zn[k + 1], Dn[k], Dn[k + 1])
    Pz = hermite_coeffs(s0, s1, Zn[k], Zn[k + 1], Dn[k], Dn[k + 1])
    FS, DS, denS, FsS = F_and_D(S, Z); F_num_center = list(LAST['num'])
    if denS.contains(0) or ((denS > 0) != (sg > 0)):
        print('DENFAIL', k, s0, s1, denS.str(5), Zn[k], Zn[k+1], Dn[k], Dn[k+1], [t.str(4) for t in Z], flush=True)
        if abs(s1 - s0) > 1e-9*abs(s0): refine(k); nref += 1; continue
        raise SystemExit('s not monotone on step %d' % k)
    dl = None
    delta = fup(defect_bound(s0, s1, Pz))
    R = max(1.05*r, 1e-14)
    for it in range(6):
        Zb = [Z[i] + arb(0, fup(arb(R)*arb(rows[i]))) for i in range(5)]
        _, DB, denB, _ = F_and_D(S, Zb)
        if denB.contains(0): mu = float('inf'); break
        dmin = fdn(abs(denB)); assert dmin > 0
        assert (denB > 0) == (sg > 0)
        mu_lin = mu_T(T, Tinv, LAST['dnum'])
        # |T num| on the tube: |T num(S, z~(S))| + |T dnum T^-1|_F * R
        Tn0 = norm_T(T, F_num_center)
        TdT = T*LAST['dnum']*Tinv
        fro = arb(sum((arb(abs(TdT[i, j]).upper())**2 for i in range(5) for j in range(5)), arb(0)).upper()).sqrt()
        nnum = Tn0 + fro*R
        dd = Tinv.transpose()*arb_mat([[t] for t in LAST['dden']])
        ndd = arb(sum((arb(abs(dd[i, 0]).upper())**2 for i in range(5)), arb(0)).upper()).sqrt()
        mutA = arb(fup(arb(mu_lin) + nnum*ndd/arb(dmin)))
        mu = fup(mutA/arb(fup(abs(denB)))) if mutA < 0 else fup(mutA/arb(dmin))
        try:
            mu2 = mu_T(T, Tinv, DB if sg > 0 else -DB)
            mu = min(mu, mu2)
        except AssertionError:
            pass
        h = abs(s1 - s0)
        if mu == float('inf'): break
        hA = abs(arb(s1) - arb(s0)); muA = arb(mu)
        if mu != 0:
            r1 = fup(arb(r)*(muA*hA).exp() + arb(delta)*(muA*hA).expm1()/muA)
        else:
            r1 = fup(arb(r) + arb(delta)*hA)
        if max(r, r1) <= R: break
        R = 1.05*max(r, r1)
    else:
        if abs(s1 - s0) > 1e-9*abs(s0): refine(k); nref += 1; continue
        raise SystemExit('tube radius not closed at step %d (s=%.4f r=%.3e R=%.3e mu=%.3e delta=%.3e)' % (k, s1, r, R, mu, delta))
    if mu == float('inf'):
        if abs(s1 - s0) > 1e-9*abs(s0): refine(k); nref += 1; continue
        raise SystemExit('den contains 0 on tube box at s=%.5f' % s0)
    if mu > MUREF and r1 > max(RFLOOR, r*GROW) and abs(s1 - s0) > 1e-7*abs(s0) and nref < 50000000:
        refine(k); nref += 1; continue
    r = r1; maxr = max(maxr, r); mus.append(mu)
    if k % 200 == 0 or k == len(nodes) - 2 or k < 3 or False:
        print('  step %5d s=%.5f r=%.3e mu=%.3e delta=%.2e refinements=%d (%.0fs)' % (k, s1, r, mu, delta, nref, time.time() - t0), flush=True)
    k += 1
# ---------- end: box inside the certified basin?
Send = arb(s_end); Zend = [A_(t) + arb(0, fup(arb(r)*arb(rows[i]))) for i, t in enumerate(Zn[-1])]
x = xof(Send, Zend)
ystar_a = [A_(t) + arb(0, 1e-15) for t in ysn]     # y* certified in basin.py to 1e-20 (Krawczyk); use 1e-15 margin
d = arb_mat([[x[i] - ystar_a[i]] for i in range(6)]); Pa = arb_mat([[A_(t) for t in row] for row in Pb])
Vb = (d.transpose()*Pa*d)[0, 0]
inside = Vb < arb(rmaxb)**2
print(WHICH, 'END: r=%.3e (max %.3e), V at end box <= %.3e, basin level rmax^2 = %.3e, INSIDE BASIN: %s' % (r, maxr, float(Vb.upper()), rmaxb**2, inside))
json.dump(dict(which=WHICH, steps=len(nodes) - 1, refinements=nref, r_end=r, r_max=maxr, inside=bool(inside), s_end=s_end), open(_os.path.join(_HERE, 'tube_%s.json') % WHICH, 'w'))
