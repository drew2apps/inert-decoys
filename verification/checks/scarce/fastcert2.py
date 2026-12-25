"""Second-order certificate (Proposition C of THEOREM_EXPLICIT.md): decoupled coordinates w~ = y - h - eps*h1.

Steps (rigorous except the LP that chooses W):
  1. first-order tube (as in fastcert):  N(w) <= eps*rhat1 on every compact invariant set, all eps <= eps*
  2. R0 = rhat1 + sup N(h1)  ->  N(w~) <= eps*R0
  3. S0 = sup N(F/eps) over X in T, eps in [0, eps*], w~ = eps*W, N(W) <= R0  ->  N(w~) <= eps^2 * S0/kappa
     then iterate S_k = sup N(F/eps) with w~ = eps^2 W, N(W) <= R_k, R_{k+1} = S_k/kappa, until self-consistent:
     final rhat2 with S(rhat2)/kappa <= rhat2  (forward invariance of {N(w~) <= eps^2 rhat2} for every eps <= eps*)
  4. LP for W on floating samples;  5. interval verification of
        T_c(X) + eps*(G1)_c + sum_{k=2..4} eps^k colabs(G_k(v))_c  < 0   for every column c, box, tube vertex v.
Usage: python3 -I fastcert2.py <name> <eps*> [infl] [margin] [budget_s] [tube_depth=8]
"""
import sys, json, time
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from ival import IV
from model import *
from model2 import *
from lift import *
import certify as CT
import fastcert as FC

INF = np.inf
dn, upr = FC.dn, FC.upr


def Nabs(u1, u2):
    return abs(u1) + abs(u2) + abs(u1 + u2)


def sup_adaptive(fn, depth_max=8, tol=0.3):
    """adaptive upper bound of sup over X in T of fn(X0, X2, X1) -> (NE, NF) (intervals)."""
    best = [0.0, 0.0]; lower = [0.0, 0.0]
    stack = [((0.0, 1.0, 0.0, 1.0), 0, [float('inf')] * 2)]; nb = 0
    while stack:
        b, d, upar = stack.pop()
        if not CT.in_T(b):
            continue
        X0, X2, X1 = CT.box_vars(b)
        r = fn(X0, X2, X1)
        u = [CT.up(r[0]), CT.up(r[1])]
        m = ((b[0] + b[1]) / 2, (b[2] + b[3]) / 2)
        if m[0] + m[1] <= 1:
            rm = fn(IV(m[0]), IV(m[1]), IV(1) - IV(m[0]) - IV(m[1]), point=True)
            lower = [max(lower[0], rm[0].lo), max(lower[1], rm[1].lo)]
        improving = any(u[i] < 0.98 * upar[i] for i in range(2)) or d < 3
        if d < depth_max and improving and any(u[i] > (1 + tol) * max(lower[i], 1e-300) and u[i] > best[i] for i in range(2)):
            x0m = (b[0] + b[1]) / 2; x2m = (b[2] + b[3]) / 2
            for nb_ in ((b[0], x0m, b[2], x2m), (x0m, b[1], b[2], x2m), (b[0], x0m, x2m, b[3]), (x0m, b[1], x2m, b[3])):
                stack.append((nb_, d + 1, u))
        else:
            best = [max(best[0], u[0]), max(best[1], u[1])]; nb += 1
    return best, lower, nb


def wbox(R):
    """interval box containing the N-balls of radii (R_E, R_F) (|w_i| <= R/2)."""
    return [IV(-R[0] / 2, R[0] / 2), IV(-R[0] / 2, R[0] / 2), IV(-R[1] / 2, R[1] / 2), IV(-R[1] / 2, R[1] / 2)]


def tube2(Pa, kE, kF, eps, rhat1, log=None):
    epsI = IV(0.0, eps)

    def nh1(X0, X2, X1, point=False):
        so = second_order(Pa, X0, X2, X1); h1 = so['h1']
        return Nabs(h1[0], h1[1]), Nabs(h1[2], h1[3])
    sh1, _, _ = sup_adaptive(nh1)
    R = [rhat1[0] + sh1[0], rhat1[1] + sh1[1]]
    hist = [dict(step='R0', R=R, sup_h1=sh1)]

    def make(Rcur, outer):
        Wb = wbox(Rcur)
        def fn(X0, X2, X1, point=False):
            so = second_order(Pa, X0, X2, X1)
            F = F_over_eps_outer(Pa, so, epsI, Wb) if outer else F_over_eps(Pa, so, epsI, Wb)
            return Nabs(F[0], F[1]), Nabs(F[2], F[3])
        return fn
    S, _, _ = sup_adaptive(make(R, True))
    R = [S[0] / float(kE), S[1] / float(kF)]
    hist.append(dict(step='R1 (from outer)', R=R))
    if log: print('  tube2', hist[-1], flush=True)
    for it in range(8):
        S, lo, _ = sup_adaptive(make(R, False))
        Rn = [S[0] / float(kE), S[1] / float(kF)]
        hist.append(dict(step=f'R{it+2}', R=Rn, lower=lo))
        if log: print('  tube2', hist[-1], flush=True)
        if Rn[0] <= R[0] and Rn[1] <= R[1]:
            # self-consistent: S(R)/kappa <= R  -> {N(w~) <= eps^2 R} forward invariant for all eps <= eps*
            # (and absorbing: every compact invariant set has N(w~) <= eps^2 Rn).  Tighten while it pays.
            if Rn[0] > 0.7 * R[0] and Rn[1] > 0.7 * R[1]:
                return R, hist
            R = [Rn[0] * 1.02, Rn[1] * 1.02]
            continue
        R = [max(Rn[0], R[0]) * 1.02, max(Rn[1], R[1]) * 1.02]
    return None, hist


def lift_k(J):
    return FC.lift_iv(J)


def float_G2(Pf, X0, X2, rhat, eps):
    """list [H, G(v) for v in VERTS] at eps (floating point)."""
    J, Jv, so = jac2_parts(Pf, X0, X2, 1 - X0 - X2)
    H = np.array(H_struct(Pf, X0, X2))
    Mf, Mpf = FC._M, FC._Mp
    lift = lambda A: Mf @ np.array(compound2(A, 0.0)) @ Mpf
    G = [None] + [lift(J[k]) for k in range(1, 5)]
    Gv = [[lift(Jv[k][m]) if Jv[k][m] is not None else None for m in range(4)] for k in range(5)]
    rk = [rhat[0], rhat[0], rhat[1], rhat[1]]
    out = [H]
    for v in CT.VERTS:
        tot = H.copy()
        for k in range(1, 5):
            Gk = G[k].copy()
            for m in range(4):
                if Gv[k][m] is not None:
                    Gk = Gk + rk[m] * float(v[m]) * Gv[k][m]
            tot = tot + eps ** k * Gk
        out.append(tot)
    return out


def verify2(Pa, W, rhat, eps, depth_max=26, init=3, log=None, budget_s=1700):
    W = np.array(W, float)
    Wr = upr(W[:, None] / W[None, :])
    coeffs = FC.H_affine(Pa, Wr)
    verts = np.array([[float(v[0]) * rhat[0], float(v[1]) * rhat[0], float(v[2]) * rhat[1], float(v[3]) * rhat[1]]
                      for v in CT.VERTS])
    nv = len(verts); idx = np.arange(24)
    epk = [1.0, eps, upr(eps * eps), upr(upr(eps * eps) * eps), upr(upr(eps * eps) * upr(eps * eps))]
    stack = []; n0 = 2 ** init
    for i in range(n0):
        for j in range(n0):
            b = (i / n0, (i + 1) / n0, j / n0, (j + 1) / n0)
            if CT.in_T(b):
                stack.append((b, 0))
    nbox = 0; worst = -INF; t0 = time.time(); failed = None; maxdepth = 0
    while stack:
        b, d = stack.pop()
        X0, X2, X1 = CT.box_vars(b)
        TH = FC.T_upper(coeffs, X0, X1, X2)
        ok = float(TH.max()) <= 0
        vmax = None
        if ok:
            J, Jv, so = jac2_parts(Pa, X0, X2, X1)
            Hiv = FC.ivmat(H_struct(Pa, X0, X2, X1))
            tot = TH[None, :].repeat(nv, 0)
            for k in range(1, 5):
                Gk = lift_k(J[k])
                Glo = np.broadcast_to(Gk[0], (nv, 24, 24)).copy(); Ghi = np.broadcast_to(Gk[1], (nv, 24, 24)).copy()
                for m in range(4):
                    if Jv[k][m] is None:
                        continue
                    src = lift_k(Jv[k][m]); ck = verts[:, m][:, None, None]
                    plo = np.where(ck >= 0, ck * src[0], ck * src[1]); phi = np.where(ck >= 0, ck * src[1], ck * src[0])
                    Glo = dn(Glo + dn(plo)); Ghi = upr(Ghi + upr(phi))
                if k == 1:
                    pos = dn(Hiv[0][None] + dn(eps * Glo)) >= 0
                    mag = np.where(pos, Ghi, np.maximum(np.abs(Glo), np.abs(Ghi)))
                    mag[:, idx, idx] = 0.0
                    Sp = np.einsum('vrc,rc->vc', np.maximum(mag, 0), Wr) * (1 + 1e-13)
                    Sn = np.einsum('vrc,rc->vc', np.minimum(mag, 0), Wr) * (1 - 1e-13)
                    col = upr(upr(Ghi[:, idx, idx] + Sp) + Sn)
                else:
                    mag = np.maximum(np.abs(Glo), np.abs(Ghi))
                    col = np.einsum('vrc,rc->vc', mag, Wr) * (1 + 1e-13)
                tot = upr(tot + upr(epk[k] * col))
            vmax = float(tot.max())
            ok = vmax < 0
        if ok:
            nbox += 1; worst = max(worst, vmax); maxdepth = max(maxdepth, d)
        else:
            if d >= depth_max:
                failed = dict(box=b, val=vmax); break
            x0m = (b[0] + b[1]) / 2; x2m = (b[2] + b[3]) / 2
            for nb in ((b[0], x0m, b[2], x2m), (x0m, b[1], b[2], x2m), (b[0], x0m, x2m, b[3]), (x0m, b[1], x2m, b[3])):
                if CT.in_T(nb):
                    stack.append((nb, d + 1))
        if log and nbox and nbox % 2000 == 0 and ok:
            print(f'  boxes ok {nbox}, pending {len(stack)}, worst {worst:.3e}, t={time.time()-t0:.0f}s', file=log, flush=True)
        if time.time() - t0 > budget_s:
            failed = dict(reason='time budget exceeded', pending=len(stack)); break
    return dict(ok=failed is None, boxes=nbox, worst_mu_bound=worst, failed=failed, max_depth=maxdepth,
                seconds=time.time() - t0)


def main():
    name = sys.argv[1]; eps = float(sys.argv[2]); infl = float(sys.argv[3]) if len(sys.argv) > 3 else 0.05
    margin = float(sys.argv[4]) if len(sys.argv) > 4 else 0.01
    budget = float(sys.argv[5]) if len(sys.argv) > 5 else 1700
    pp = CT.PARAMS[name]; Pa = CT.rates_arb(pp); Pf = CT.rates_float(pp)
    kE, kF = CT.kappas(pp)
    out = dict(params={k: [str(x) for x in v] if isinstance(v, tuple) else str(v) for k, v in pp.items()},
               eps_star=eps, kappa_E=str(kE), kappa_F=str(kF), order=2)
    t0 = time.time()
    rho0, _, _ = CT.sup_rho(Pa, CT.y_full(Pa), depth_max=5, tol=0.5)
    r0 = [eps * rho0[0] / float(kE) * (1 + 1e-9), eps * rho0[1] / float(kF) * (1 + 1e-9)]
    rho1, _, _ = CT.sup_rho(Pa, CT.y_tube(Pa, r0[0], r0[1]), depth_max=13, tol=0.25)
    rhat1 = [rho1[0] / float(kE), rho1[1] / float(kF)]
    out.update(rho0_upper=rho0, rho1_upper=rho1, rhat1=rhat1)
    print(json.dumps(out), flush=True)
    import os
    depth = int(sys.argv[6]) if len(sys.argv) > 6 else 8
    cache = f'tube2_{name}_eps{eps:g}_d{depth}.json'
    if os.path.exists(cache):                       # checkpoint (the tube is a rigorous bound; reuse is safe)
        cj = json.load(open(cache)); R, hist = cj['R'], cj['hist']
    else:
        global sup_adaptive
        _sa = sup_adaptive
        sup_adaptive = lambda fn, depth_max=depth, tol=0.3: _sa(fn, depth_max=depth, tol=tol)
        R, hist = tube2(Pa, kE, kF, eps, rhat1, log=sys.stdout)
        sup_adaptive = _sa
        json.dump(dict(R=R, hist=hist, rhat1=rhat1), open(cache, 'w'), indent=1)
    out['tube2_history'] = hist
    if R is None:
        out['verified'] = False; print('tube iteration did not close', flush=True)
    else:
        rhat = [R[0] * (1 + infl), R[1] * (1 + infl)]
        out['rhat2'] = rhat; out['tube_radius'] = [eps * eps * rhat[0], eps * eps * rhat[1]]
        print('  rhat2 =', rhat, f't={time.time()-t0:.0f}s', flush=True)
        pts = CT.sample_points()
        allm = [float_G2(Pf, a, b, rhat, eps) for (a, b) in pts]
        active = list(range(0, len(pts), max(1, len(pts) // 40)))
        for rnd in range(10):
            res = None
            for it in range(40):
                res = CT.lp_weights([allm[i] for i in active], eps, margin)
                if res.status != 0:
                    break
                viol = [(CT.lp_violation(res.x, mats, margin), i) for i, mats in enumerate(allm) if i not in active]
                viol = [x for x in viol if x[0] > 1e-9]
                if not viol:
                    break
                viol.sort(reverse=True); active += [i for _, i in viol[:25]]
            print(f'  round {rnd}: LP status {res.status}, active {len(active)}, t={time.time()-t0:.0f}s', flush=True)
            if res.status != 0:
                out['verified'] = False; out['lp_status'] = int(res.status); break
            W = [float(np.float32(w)) for w in res.x / res.x.min()]
            v = verify2(Pa, W, rhat, eps, log=sys.stdout, budget_s=budget)
            print('  verify:', {k: v[k] for k in ('ok', 'boxes', 'worst_mu_bound', 'failed', 'seconds')}, flush=True)
            if v['ok'] or 'box' not in (v['failed'] or {}):
                out['W'] = W; out['verify'] = v; out['verified'] = v['ok']; break
            bx = v['failed']['box']
            for (a_, b_) in [((bx[0] + bx[1]) / 2, (bx[2] + bx[3]) / 2), (bx[0], bx[2])]:
                if a_ + b_ <= 1:
                    pts.append((a_, b_)); allm.append(float_G2(Pf, a_, b_, rhat, eps)); active.append(len(pts) - 1)
    out['seconds'] = time.time() - t0
    json.dump(out, open(f'{name}_o2_eps{eps:g}.json', 'w'), indent=1)
    print(json.dumps({k: out.get(k) for k in ('eps_star', 'verified', 'seconds')}), flush=True)


if __name__ == '__main__':
    main()
