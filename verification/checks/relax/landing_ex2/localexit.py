"""certified LOCAL exit of the fast fibre from each fold (Arb).  Coordinates x = e + s v* + B* zeta with the
true kernel vectors v* (J v*=0), w* (w* J=0, w*.v*=1) of J(e), B* = (I - v* w*^T) B0, L = rows 2..6 of [v*,B*]^{-1}.
Since f is exactly quadratic,  s' = w*.Q(x,x),  zeta' = A zeta + L Q(x,x),  A = L J B*,  x = s v* + B* zeta.
On the cone K = {0 < sgn*s <= sigma, |zeta|_P <= kappa s^2} we certify  (i) sgn*s' > 0  and  (ii) inflow through the
side |zeta|_P = kappa s^2.  With kappa > 2 q0/lambda >= |h''(0)/2|_P (centre-manifold 2-jet), the departing fibre
lies in K near e, hence crosses {s = sgn*sigma} inside the disc |zeta|_P <= kappa sigma^2.  Writes localexit.json."""
import os as _os
_HERE = _os.path.dirname(_os.path.abspath(__file__))
_STUDY = _os.environ.get('STUDY_DIR', _os.path.join(_HERE, 'study'))
_CERT = _os.environ.get('CERT_JSON', _os.path.join(_STUDY, 'cert_folds.json'))

import sys, json, numpy as np
sys.path.insert(0, _STUDY)
import fastsys, flint
from flint import arb, arb_mat
flint.ctx.prec = 200
from scipy.linalg import solve_continuous_lyapunov
C = json.load(open(_CERT))
def conc(q, F):          # second example: chart (q, F) = ([Mp], [F]); E from the kinase law E + ME + MpE = 8
    E = (8 - 16*q*F)/(1 + 4*q)
    return dict(Mp=q, Mpp=2*q*E/F, ME=16*q*F, MpE=4*q*E, MppF=8*q*E, MpF=4*q*F, F=F, E=E)
def uf(q, F):            # u = 15 - (F + MppF + MpF): the decoy lowers the phosphatase (and substrate) total
    E = (8 - 16*q*F)/(1 + 4*q); return 15 - F - 8*q*E - 4*q*F
def det(M):
    n = len(M)
    if n == 1: return M[0][0]
    s = arb(0)
    for j in range(n):
        s += (-1)**j*M[0][j]*det([r[:j] + r[j+1:] for r in M[1:]])
    return s
K8 = fastsys.K
G = {'M': [-1]*6, 'E': [0,0,-1,-1,0,0], 'F': [0,0,0,0,-1,-1], 'Mp': [1,0,0,0,0,0], 'Mpp': [0,1,0,0,0,0]}
FLUX = [(K8[0], 'M', 'E', [0,0,1,0,0,0]), (K8[2], 'Mp', 'E', [-1,0,0,1,0,0]), (K8[4], 'Mpp', 'F', [0,-1,0,0,1,0]), (K8[6], 'Mp', 'F', [-1,0,0,0,0,1])]
def col(v): return arb_mat([[arb(t) if not isinstance(t, arb) else t] for t in v])
def dot(a, b): return sum((arb(x)*y for x, y in zip(a, b)), arb(0))
def Qf(x, y):
    out = [arb(0)]*6
    for kk, a_, b_, st in FLUX:
        c = arb(kk)/2*(dot(G[a_], x)*dot(G[b_], y) + dot(G[a_], y)*dot(G[b_], x))
        out = [o + c*t for o, t in zip(out, st)]
    return out
def posdef(M, n):
    return all(arb_mat([[M[i, j] for j in range(k)] for i in range(k)]).det() > 0 for k in range(1, n + 1))
res = {}
for fd in C['folds']:
    q, F_ = arb(fd['q']), arb(fd['F']); c = conc(q, F_); u = uf(q, F_)
    y = [c[s] for s in ['Mp', 'Mpp', 'ME', 'MpE', 'MppF', 'MpF']]
    lab = 'A (u=%s)' % u.str(8) if u > 8 else 'B (u=%s)' % u.str(8)
    J = fastsys.jac(y, u)
    Adj = [[(-1)**(i + j)*det([[J[r][cc] for cc in range(6) if cc != i] for r in range(6) if r != j]) for j in range(6)] for i in range(6)]
    jc = max(range(6), key=lambda j: max(abs(float(Adj[i][j].mid())) for i in range(6)))
    ir = max(range(6), key=lambda i: max(abs(float(Adj[i][j].mid())) for j in range(6)))
    v = [Adj[i][jc] for i in range(6)]; w = Adj[ir]
    vnorm = arb(float(np.linalg.norm([float(t.mid()) for t in v])))
    v = [t/vnorm for t in v]
    wv = sum((x*y for x, y in zip(w, v)), arb(0)); w = [t/wv for t in w]                    # w*.v* = 1, |v*|~1
    Jm = np.array([[float(t.mid()) for t in r] for r in J])
    # B0: float basis of ker(w_mid)
    wm = np.array([float(t.mid()) for t in w]); _, _, Vt = np.linalg.svd(wm[None, :]); B0 = Vt[1:].T
    Pi = arb_mat([[(arb(1) if i == j else arb(0)) - v[i]*w[j] for j in range(6)] for i in range(6)])
    Bs = Pi*arb_mat([[arb(float(B0[i, j])) for j in range(5)] for i in range(6)])
    Mfull = arb_mat([[v[i]] + [Bs[i, j] for j in range(5)] for i in range(6)])
    Minv = Mfull.inv()
    L = arb_mat([[Minv[i, j] for j in range(6)] for i in range(1, 6)])
    Ja = arb_mat(J)
    # guards: the input ball must contain a true fold (equilibrium with J v* = 0 and w* J = 0)
    fe = fastsys.fast(y, u)
    assert all(t.contains(0) for t in fe), 'GUARD: f(e) != 0 (fold ball is not an equilibrium)'
    Jv = Ja*col(v); wJ = [sum((w[i]*J[i][j] for i in range(6)), arb(0)) for j in range(6)]
    assert all(Jv[i, 0].contains(0) for i in range(6)), 'GUARD: J v* != 0'
    assert all(t.contains(0) for t in wJ), 'GUARD: w* J != 0'
    A = L*Ja*Bs
    Am = np.array([[float(A[i, j].mid()) for j in range(5)] for i in range(5)])
    P5n = solve_continuous_lyapunov(Am.T, -np.eye(5)); P5n = (P5n + P5n.T)/2
    P5 = arb_mat([[arb(float(P5n[i, j])) for j in range(5)] for i in range(5)])
    assert posdef(P5, 5), 'GUARD: P5 not positive definite'
    Msym = -(P5*A + A.transpose()*P5)
    lam = None
    for t in np.linspace(2, 0.01, 200):
        lt = arb(float(t))/arb(float(np.linalg.eigvalsh(P5n).max()))
        if posdef(Msym - lt*P5, 5): lam = lt; break
    assert lam is not None
    # constants
    P5inv = P5.inv()
    def gam(g):                       # sup |g.B* zeta| / |zeta|_P
        gb = Bs.transpose()*col(g); return arb((gb.transpose()*P5inv*gb)[0, 0].upper()).sqrt()
    def nP(vec):                      # |vec|_P for vec in R^5
        m = (col(vec).transpose()*P5*col(vec))[0, 0]; return arb(m.upper()).sqrt()
    Lst = {tuple(st): [ (L*col(st))[i, 0] for i in range(5)] for _, _, _, st in FLUX}
    a = dot(w, Qf(v, v)) if False else sum((wi*qi for wi, qi in zip(w, Qf(v, v))), arb(0))
    LQvv = [(L*arb_mat([[t] for t in Qf(v, v)]))[i, 0] for i in range(5)]
    q0 = nP(LQvv)
    gv = {k_: abs(sum((arb(x)*y for x, y in zip(G[k_], v)), arb(0))) for k_ in G}
    gz = {k_: gam(G[k_]) for k_ in G}
    q1 = sum((arb(kk)/2*(gv[a_]*gz[b_] + gv[b_]*gz[a_])*nP(Lst[tuple(st)]) for kk, a_, b_, st in FLUX), arb(0))
    q2 = sum((arb(kk)*gz[a_]*gz[b_]*nP(Lst[tuple(st)]) for kk, a_, b_, st in FLUX), arb(0))
    ws = {tuple(st): abs(sum((wi*t for wi, t in zip(w, st)), arb(0))) for _, _, _, st in FLUX}
    c1 = sum((arb(kk)/2*(gv[a_]*gz[b_] + gv[b_]*gz[a_])*ws[tuple(st)] for kk, a_, b_, st in FLUX), arb(0))
    c2 = sum((arb(kk)*gz[a_]*gz[b_]*ws[tuple(st)] for kk, a_, b_, st in FLUX), arb(0))
    check_a = not a.contains(0); sgn = 1 if a > 0 else -1
    kappa = arb(2)*q0/lam*arb('1.25')
    best = None
    for sig in np.geomspace(1e-9, 1, 900):
        s_ = arb(float(sig))
        i_ok = (abs(a) - 2*c1*kappa*s_ - c2*kappa**2*s_**2) > 0
        ii_ok = (-(lam/2)*kappa + q0 + 2*q1*kappa*s_ + q2*kappa**2*s_**2) < 0
        if i_ok and ii_ok: best = float(sig)
        else: break
    pminP5 = float(np.linalg.eigvalsh(P5n).min())
    Bn = float(np.linalg.norm(np.array([[float(Bs[i, j].mid()) for j in range(5)] for i in range(6)]), 2))
    disc_P = (kappa*arb(best)**2)
    disc2 = float(disc_P.upper())/np.sqrt(pminP5)*Bn*1.001
    vn = float(np.linalg.norm([float(t.mid()) for t in v]))
    print(lab, 'a=w.Q(v,v)', a.str(6), 'sign', sgn, ' lambda', lam.str(4), ' q0', q0.str(4), ' q1', q1.str(4), ' q2', q2.str(4),
          ' c1', c1.str(4), ' c2', c2.str(4), ' kappa', kappa.str(4))
    print('   certified sigma =', best, ' (|v*|_2 = %.4f, so the section is at distance ~%.4f from e)' % (vn, best*vn),
          ' disc |zeta|_P <=', disc_P.str(4), ' => |x - (e + s v*)|_2 <= %.3e' % disc2)
    res[lab] = dict(e=[float(t.mid()) for t in y], u=float(u.mid()), v=[float(t.mid()) for t in v], w=[float(t.mid()) for t in w],
                    B=[[float(Bs[i, j].mid()) for j in range(5)] for i in range(6)], P5=P5n.tolist(), sigma=best, sgn=sgn,
                    discP=__import__('math').nextafter(float(disc_P.upper()), float('inf')), disc2=disc2, kappa_up=__import__('math').nextafter(float(kappa.upper()), float('inf')))
json.dump(res, open(_os.path.join(_HERE, 'localexit.json'), 'w'), indent=1)
