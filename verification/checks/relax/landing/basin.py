"""certified (Arb) Lyapunov ellipsoid around each landing equilibrium of the layer problem at u=u_A (low
target) and u=u_B (high target).  f is exactly quadratic in y, so for e = y - y*:
   f(y*+e) = f(y*) + J* e + Q(e,e),   V(e) = e^T P e,
   Vdot = 2 e^T P f(y*) + e^T (P J* + J*^T P) e + 2 e^T P Q(e,e).
We certify y* by a Krawczyk/interval-Newton test (6-dim) with u a ball, then a radius r (in the P-norm) with Vdot<0 on
the shell rho0 <= |e|_P <= r, where rho0 accounts for the y* enclosure.  Everything in arb except the choice of P."""
import os as _os
_HERE = _os.path.dirname(_os.path.abspath(__file__))
_STUDY = _os.environ.get('STUDY_DIR', _os.path.join(_HERE, '..', '..', 'studies', 'certified-cycle'))

import sys, numpy as np, mpmath as mp
sys.path.insert(0, _STUDY)
import fastsys, flint
from flint import arb, arb_mat
flint.ctx.prec = 200
mp.mp.dps = 30
exec(open(_os.path.join(_HERE, 'indep2.py')).read().split("print('fold A")[0])
xhB = ss(fB[9], high); xlA = ss(fA[9], low)
def A(x): return arb(mp.nstr(x, 30))
def red(x): return [x[i] for i in (1,2,5,6,7,8)]
out = {}
import json as _json
_CERT = _os.environ.get('CERT_JSON', _os.path.join(_STUDY, 'cert_manifold.json'))
def _u_of_fold(big):
    fd_ = [f for f in _json.load(open(_CERT))['folds'] if (arb(f['u']) > 8) == big][0]
    q_, E_ = arb(fd_['q']), arb(fd_['E']); F_ = (6 - 8*q_*E_)/(1 + 4*q_)
    return 16 - E_ - 16*q_*F_ - 4*q_*E_          # u = uf(q,E) on the certified fold ball (the u used by the tube)
for lab, uu, xt, big in [('low target at u_A', fA[9], xlA, True), ('high target at u_B', fB[9], xhB, False)]:
    ub = _u_of_fold(big)
    y0 = [A(t) for t in red(xt)]
    # --- Krawczyk for y*: K = m - C f(m) + (I - C J(Y)) (Y - m)
    Jm = np.array([[float(c.mid()) for c in row] for row in fastsys.jac(y0, ub)])
    C = np.linalg.inv(Jm); Ca = arb_mat([[arb(float(c)) for c in row] for row in C])
    r0 = 1e-20
    Y = [c + arb(0, r0) for c in y0]
    fm = fastsys.fast(y0, ub); JY = fastsys.jac(Y, ub)
    K = []
    for i in range(6):
        s = y0[i] - sum((Ca[i, j]*fm[j] for j in range(6)), arb(0))
        for j in range(6):
            cij = (1 if i == j else 0) - sum((Ca[i, l]*JY[l][j] for l in range(6)), arb(0))
            s += cij*(Y[j] - y0[j])
        K.append(s)
    ok = all(K[i].lower() > Y[i].lower() and K[i].upper() < Y[i].upper() for i in range(6))
    print(lab, 'Krawczyk y* certified:', ok)
    assert ok, 'GUARD: Krawczyk test for the landing equilibrium failed'
    ystar = Y
    # --- Lyapunov matrix P (float, then exact as arb), J* on the enclosure
    Js = np.array([[float(c.mid()) for c in row] for row in fastsys.jac(y0, ub)])
    from scipy.linalg import solve_continuous_lyapunov
    Pn = solve_continuous_lyapunov(Js.T, -np.eye(6)); Pn = (Pn + Pn.T)/2
    P = arb_mat([[arb(float(c)) for c in row] for row in Pn])
    JS = arb_mat(fastsys.jac(ystar, ub))
    Msym = -(P*JS + JS.transpose()*P)                       # should be ~ I
    # lower bound: lam with Msym - lam*P positive definite (Sylvester on arb) -> e^T Msym e >= lam*V
    def posdef(Mx):
        return all(arb_mat([[Mx[i, j] for j in range(k_)] for i in range(k_)]).det() > 0 for k_ in range(1, 7))
    lam = None
    for t in np.linspace(1, 0.05, 40):
        lt = arb(float(t))/arb(float(np.linalg.eigvalsh(Pn).max()))
        if posdef(Msym - lt*P): lam = lt; break
    # quadratic term: Q(e,e) has entries sum of k*e_a*e_b ; bound |P^{1/2}... | crudely:
    #   |2 e^T P Q(e,e)| <= 2 |P^(1/2) e| * |P^(1/2) Q(e,e)| <= 2 sqrt(V) * sqrt(pmax) * |Q(e,e)|_2
    #   |Q(e,e)|_2 <= cQ |e|_2^2 <= cQ V / pmin
    Ls = np.linalg.eigvalsh(Pn); pmin_n, pmax_n = Ls.min(), Ls.max()
    pmin = arb(float(pmin_n))*arb('0.999'); pmax = arb(float(pmax_n))*arb('1.001')
    ok2 = posdef(P - pmin*arb_mat(np.eye(6).tolist())) and posdef(pmax*arb_mat(np.eye(6).tolist()) - P)
    assert ok2, 'GUARD: Lyapunov matrix bounds pmin, pmax not verified'
    # cQ from the exact bilinear structure: Q(e,e)_i = 1/2 D2f; D2f(e,e) via second difference on unit vectors bound:
    # |Q(e,e)|_2 <= sum over bilinear fluxes |k||e_a||e_b| * |column| ; compute exactly: Q(e,e) = f(y*+e)-f(y*)-J e
    # Use bound: each flux v=k*a*b (a,b affine in e with gradient vectors ga,gb) gives k*(ga.e)(gb.e); |.|<=k|ga||gb||e|^2
    K8 = fastsys.K
    # gradients of (M,E,F,Mp,Mpp) w.r.t. y: M:-1*6, E:-(ME+MpE), F:-(MppF+MpF)
    g = {'M': np.full(6, -1.0), 'E': np.array([0,0,-1,-1,0,0.]), 'F': np.array([0,0,0,0,-1,-1.]),
         'Mp': np.eye(6)[0], 'Mpp': np.eye(6)[1]}
    fluxes = [(K8[0], 'M', 'E', [0,0,1,0,0,0]), (K8[2], 'Mp', 'E', [-1,0,0,1,0,0]),
              (K8[4], 'Mpp', 'F', [0,-1,0,0,1,0]), (K8[6], 'Mp', 'F', [-1,0,0,0,0,1])]
    cQ = sum(kk*np.linalg.norm(g[a])*np.linalg.norm(g[b])*np.linalg.norm(st) for kk, a, b, st in fluxes)*1.0001
    cQa = arb(float(cQ))
    # tight rigorous bound in the P inner product: |g.e| <= sqrt(g^T P^-1 g) sqrt(V);  2 e^T P Q <= 2 sqrt(V) |Q|_P
    Pinv = P.inv()
    def gnorm(gv):
        ga = arb_mat([[arb(float(t))] for t in gv]); return (ga.transpose()*Pinv*ga)[0, 0].sqrt()
    def stnorm(sv):
        sa = arb_mat([[arb(float(t))] for t in sv]); return (sa.transpose()*P*sa)[0, 0].sqrt()
    cQP = sum((arb(float(kk))*gnorm(g[a_])*gnorm(g[b_])*stnorm(st) for kk, a_, b_, st in fluxes), arb(0))
    fy = fastsys.fast(ystar, ub); fa = arb_mat([[c] for c in fy])
    nfP = (fa.transpose()*P*fa)[0, 0]; nfP = arb(nfP.upper()).sqrt() if not nfP.is_finite() is False else nfP
    # Vdot <= -lam rho^2 + 2 cQP rho^3 + 2 nfP rho ,  rho = sqrt(V)
    def vdot_neg(rho):
        rho = arb(rho); return (-lam*rho**2 + 2*cQP*rho**3 + 2*nfP*rho) < 0
    rhos = [r for r in np.geomspace(1e-14, 10, 600) if vdot_neg(r)]
    rmin, rmax = (min(rhos), max(rhos)) if rhos else (None, None)
    print(lab, 'lam', lam.str(5), 'cQ_P', cQP.str(5), '|f(y*)|_P', nfP.str(3), 'Vdot<0 on shell sqrt(V) in [%.2e, %.4e]' % (rmin, rmax),
          ' 2-norm ball inside basin: radius %.4e' % (rmax/np.sqrt(pmax_n)))
    _ys = [float(c.mid()) for c in ystar]
    assert all((arb(_ys[i]) + arb(0, 1e-15)).contains(ystar[i]) for i in range(6)), 'GUARD: float centre +/- 1e-15 does not contain the Krawczyk ball'
    out[lab] = dict(ystar=_ys, P=Pn.tolist(), rmax=rmax, pmax=pmax_n, pmin=pmin_n)
import json; json.dump(out, open(_os.path.join(_HERE, 'basins.json'), 'w'))
