"""certified (Arb) Lyapunov ellipsoid around each landing equilibrium of the layer problem at u=u_A (low
target) and u=u_B (high target).  f is exactly quadratic in y, so for e = y - y*:
   f(y*+e) = f(y*) + J* e + Q(e,e),   V(e) = e^T P e,
   Vdot = 2 e^T P f(y*) + e^T (P J* + J*^T P) e + 2 e^T P Q(e,e).
We certify y* by a Krawczyk/interval-Newton test (6-dim) with u a ball, then a radius r (in the P-norm) with Vdot<0 on
the shell rho0 <= |e|_P <= r, where rho0 accounts for the y* enclosure.  Everything in arb except the choice of P."""
import os as _os
_HERE = _os.path.dirname(_os.path.abspath(__file__))
_STUDY = _os.environ.get('STUDY_DIR', _os.path.join(_HERE, 'study'))

import sys, numpy as np, mpmath as mp
sys.path.insert(0, _STUDY)
import fastsys, flint
from flint import arb, arb_mat
flint.ctx.prec = 200
mp.mp.dps = 30
# --- second example: the landing equilibria of the layer problem at u = u_fold, from the exact curve S (graph over
# xi = [MpF]) and Newton in the full mass-action system (mpmath, 30 digits); certified below by Krawczyk.
import json as _json
_CERT = _os.environ.get('CERT_JSON', _os.path.join(_STUDY, 'cert_folds.json'))
_RC = _json.load(open(_os.path.join(_HERE, 'study', 'reduce_check.json')))[1]
def A(x): return arb(mp.nstr(x, 30))
def red(x): return [x[i] for i in (1,2,5,6,7,8)]
def _fold(big):
    return [f for f in _json.load(open(_CERT))['folds'] if (arb(f['u']) > 8) == big][0]
def _u_of_fold(big):
    fd_ = _fold(big); q_, F_ = arb(fd_['q']), arb(fd_['F']); E_ = (8 - 16*q_*F_)/(1 + 4*q_)
    return 15 - F_ - 8*q_*E_ - 4*q_*F_          # u = uf(q,F) on the certified fold ball (the u used by the tube)
def _state_at_xi(xi):
    import sympy as sp
    qs, xs = sp.symbols('q xi', positive=True)
    C = sp.sympify(_RC['cubic_in_q'], locals={'q': qs, 'xi': xs}).subs(xs, sp.Float(xi, 40))
    qv = [r for r in sp.Poly(C, qs).nroots(n=40, maxsteps=500) if r.is_real and r > 0][0]
    q_ = mp.mpf(str(qv)); F_ = mp.mpf(xi)/(4*q_); E_ = (8 - 16*q_*F_)/(1 + 4*q_)
    a_ = 16*q_*F_; b_ = q_*E_
    return [a_/(2*E_), q_, 2*b_/F_, E_, F_, a_, 4*b_, 8*b_, a_/4]      # (M,Mp,Mpp,E,F,ME,MpE,MppF,MpF)
def _newton_red(y, uu):
    y = [mp.mpf(t) for t in y]
    for _ in range(60):
        fv = mp.matrix(fastsys.fast(y, uu)); Jv = mp.matrix(fastsys.jac(y, uu))
        dy = mp.lu_solve(Jv, fv); y = [y[i] - dy[i] for i in range(6)]
        if mp.norm(dy) < mp.mpf(10)**-28: break
    return y
uA = mp.mpf(_u_of_fold(True).mid().str(40, radius=False)) if hasattr(arb, 'str') else None
uB = mp.mpf(_u_of_fold(False).mid().str(40, radius=False))
# fold A (u_max = u_2) lands on the left arc at xi_L; fold B (u_min = u_1) lands on the right arc at xi_R
xlA = _newton_red(red(_state_at_xi(_RC['landing_from_fold2_xi'])), uA)   # already in reduced coordinates
xhB = _newton_red(red(_state_at_xi(_RC['landing_from_fold1_xi'])), uB)
out = {}
for lab, xt, big in [('low target at u_A', xlA, True), ('high target at u_B', xhB, False)]:
    ub = _u_of_fold(big)
    y0 = [A(t) for t in xt]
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
