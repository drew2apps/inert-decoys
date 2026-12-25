"""Vectorised rigorous verification step (replaces certify.verify; same mathematics, ~50x faster).

Per box of X:  the Jacobian parts (jac_parts) and H are enclosed with scalar interval arithmetic (ival.IV);
the lift G = M J^[2] M+ is a fixed integer-linear map L (576 x 36) applied to interval matrices in numpy; every
floating-point operation on interval endpoints is followed by one-ulp outward rounding (np.nextafter), which is
rigorous because IEEE operations are correctly rounded.  Usage:
  python3 -I fastcert.py <name> <eps*> [infl] [margin] [budget_s]
"""
import sys, json, time
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from ival import IV
from model import *
from lift import *
import certify as CT

INF = np.inf
dn = lambda x: np.nextafter(x, -INF)
upr = lambda x: np.nextafter(x, INF)

# integer map L: vec(J) (36) -> vec(G) (576), G = M compound2(J) M+
_M, _Mp = (np.array(m, float) for m in lift_matrices(1.0))
L = np.zeros((576, 36))
for a in range(6):
    for b in range(6):
        E = np.zeros((6, 6)); E[a, b] = 1.0
        L[:, 6 * a + b] = (_M @ np.array(compound2(E.tolist(), 0.0)) @ _Mp).ravel()
assert np.all(L == np.round(L))
Lp = np.maximum(L, 0); Lm = np.maximum(-L, 0); Labs = np.abs(L)
NNZ = int((L != 0).sum(1).max())


def ivmat(J):
    lo = np.array([[x.lo for x in row] for row in J]); hi = np.array([[x.hi for x in row] for row in J])
    return lo, hi


def lift_iv(J):
    lo, hi = ivmat(J); lo = lo.ravel(); hi = hi.ravel()
    glo = Lp @ lo - Lm @ hi; ghi = Lp @ hi - Lm @ lo
    mag = Labs @ np.maximum(np.abs(lo), np.abs(hi))
    err = mag * (2.0 * NNZ * 2.0 ** -52) + 1e-300
    return (glo - err).reshape(24, 24), (ghi + err).reshape(24, 24)


def scal(c, lo, hi):
    """exact float scalar c times interval matrix."""
    if c >= 0:
        return dn(c * lo), upr(c * hi)
    return dn(c * hi), upr(c * lo)


def add(a, b):
    return dn(a[0] + b[0]), upr(a[1] + b[1])


def mu_w(lo, hi, Wr):
    """upper bound of max_c [G_cc + sum_{r!=c} W_r/W_c |G_rc|]; lo, hi shape (..., 24, 24); Wr[r, c] = W_r/W_c
    rounded up."""
    mag = np.maximum(np.abs(lo), np.abs(hi))
    n = lo.shape[-1]
    idx = np.arange(n)
    mag[..., idx, idx] = 0.0
    S = np.einsum('...rc,rc->...c', mag, Wr) * (1 + 1e-13)
    d = hi[..., idx, idx]
    tot = np.where((d == 0) & (S == 0), 0.0, upr(d + S))      # an exactly zero column stays 0
    return tot.max(axis=-1)


def norm_w(lo, hi, Wr):
    mag = np.maximum(np.abs(lo), np.abs(hi))
    return (np.einsum('...rc,rc->...c', mag, Wr) * (1 + 1e-13)).max(axis=-1)


def H_affine(Pa, Wr):
    """H(X) is affine in (X0, X1, X2) with Metzler sign pattern.  Returns interval coefficient vectors (lo, hi) of
    T_c(X) = H_cc + sum_{r != c} (W_r/W_c) H_rc = t0 + tX0*X0 + tX1*X1 + tX2*X2   (one entry per column c)."""
    z, o = IV(0), IV(1)
    base = ivmat(H_struct(Pa, z, z, z))
    out = []
    for X in ((o, z, z), (z, o, z), (z, z, o)):
        Hx = ivmat(H_struct(Pa, X[0], X[2], X[1]))      # H_struct(P, X0, X2, X1)
        ex = (Hx[0] == Hx[1]) & (base[0] == base[1]) & (Hx[0] == base[0])     # exactly equal entries
        out.append((np.where(ex, 0.0, dn(Hx[0] - base[1])), np.where(ex, 0.0, upr(Hx[1] - base[0]))))
    mats = [base] + out
    idx = np.arange(24)
    coeffs = []
    for (lo, hi) in mats:
        offl = lo.copy(); offh = hi.copy(); offl[idx, idx] = 0; offh[idx, idx] = 0
        Sl = np.einsum('rc,rc->c', offl, Wr); Sh = np.einsum('rc,rc->c', offh, Wr)
        cl = dn(dn(lo[idx, idx] + dn(Sl - np.abs(Sl) * 1e-13)) - 1e-300)
        ch = upr(upr(hi[idx, idx] + upr(Sh + np.abs(Sh) * 1e-13)) + 1e-300)
        # column 0 (the SS coordinate) of H is identically zero: keep it exactly 0
        assert np.all(lo[:, 0] == 0) and np.all(hi[:, 0] == 0)
        cl[0] = 0.0; ch[0] = 0.0
        coeffs.append((cl, ch))
    return coeffs


def T_upper(coeffs, X0, X1, X2):
    """upper bound of T_c over the box (X intervals with X >= 0)."""
    (c0l, c0h), (a_l, a_h), (b_l, b_h), (d_l, d_h) = coeffs
    tot = c0h.copy()
    for (cl, ch), X in (((a_l, a_h), X0), ((b_l, b_h), X1), ((d_l, d_h), X2)):
        tot = np.where((tot == 0) & (ch == 0), 0.0, upr(tot + upr(np.where(ch >= 0, ch * X.hi, ch * X.lo))))
    return tot


def g1_colsum(lo, hi, Wr):
    """upper bound of G_cc + sum_{r!=c} W_r/W_c |G_rc| (no H)."""
    mag = np.maximum(np.abs(lo), np.abs(hi))
    idx = np.arange(lo.shape[-1])
    mag[..., idx, idx] = 0.0
    S = np.einsum('...rc,rc->...c', mag, Wr) * (1 + 1e-13)
    return upr(hi[..., idx, idx] + S)


def verify_fast(Pa, W, rhat, eps, depth_max=26, init=3, log=None, budget_s=1700):
    W = np.array(W, float)
    Wr = upr(W[:, None] / W[None, :])
    coeffs = H_affine(Pa, Wr)
    verts = np.array([[float(v[0]) * rhat[0], float(v[1]) * rhat[0], float(v[2]) * rhat[1], float(v[3]) * rhat[1]]
                      for v in CT.VERTS])           # exact products (v_k in {0, +-1/2})
    stack = []
    n0 = 2 ** init
    for i in range(n0):
        for j in range(n0):
            b = (i / n0, (i + 1) / n0, j / n0, (j + 1) / n0)
            if CT.in_T(b):
                stack.append((b, 0))
    nbox = 0; worst = -INF; worstH = -INF; t0 = time.time(); failed = None; maxdepth = 0; area = 0.0
    while stack:
        b, d = stack.pop()
        X0, X2, X1 = CT.box_vars(b)
        TH = T_upper(coeffs, X0, X1, X2)             # column bounds of the structured part H
        mH = float(TH.max())
        ok = mH <= 0
        vmax = None
        if ok:
            Ja, Jb, Jc, Jd = jac_parts(Pa, X0, X2, X1)
            Gb = lift_iv(Jb); Gc = [lift_iv(m) for m in Jc]; Gd = [lift_iv(m) for m in Jd]
            G1lo = np.broadcast_to(Gb[0], (len(verts), 24, 24)).copy(); G1hi = np.broadcast_to(Gb[1], (len(verts), 24, 24)).copy()
            G2lo = np.zeros_like(G1lo); G2hi = np.zeros_like(G1hi)
            for k in range(4):
                ck = verts[:, k][:, None, None]
                for (Glo, Ghi, src) in ((G1lo, G1hi, Gc[k]), (G2lo, G2hi, Gd[k])):
                    plo = np.where(ck >= 0, ck * src[0], ck * src[1]); phi = np.where(ck >= 0, ck * src[1], ck * src[0])
                    Glo[:] = dn(Glo + dn(plo)); Ghi[:] = upr(Ghi + upr(phi))
            # column c:  [H + eps G1]_cc + sum w|.|  <=  T_c + eps*(G1_cc + sum w|G1_rc|)   (H_rc >= 0 off-diagonal)
            # where H_rc + eps*G1_rc >= 0 surely, |H_rc + eps G1_rc| = H_rc + eps G1_rc: use G1_rc signed (no abs loss)
            Hiv = ivmat(H_struct(Pa, X0, X2, X1))
            pos = dn(Hiv[0][None] + dn(eps * G1lo)) >= 0             # (36, 24, 24)
            idx = np.arange(24)
            magG = np.where(pos, G1hi, np.maximum(np.abs(G1lo), np.abs(G1hi)))
            magG[:, idx, idx] = 0.0
            Spos = np.einsum('vrc,rc->vc', np.maximum(magG, 0), Wr) * (1 + 1e-13)
            Sneg = np.einsum('vrc,rc->vc', np.minimum(magG, 0), Wr) * (1 - 1e-13)
            colG1 = upr(upr(G1hi[:, idx, idx] + Spos) + Sneg)          # (36, 24)
            mag2 = np.maximum(np.abs(G2lo), np.abs(G2hi))
            colG2 = np.einsum('vrc,rc->vc', mag2, Wr) * (1 + 1e-13)  # sum_r W_r/W_c |G2_rc| (diagonal included)
            tot = upr(upr(TH[None, :] + upr(eps * colG1)) + upr(upr(eps * eps) * colG2))
            val = tot.max(axis=-1)
            vmax = float(val.max())
            ok = vmax < 0
        if ok:
            nbox += 1; worst = max(worst, vmax); worstH = max(worstH, mH); maxdepth = max(maxdepth, d)
            area += (b[1] - b[0]) * (b[3] - b[2])
        else:
            if d >= depth_max:
                failed = dict(box=b, muH=mH, val=vmax)
                break
            x0m = (b[0] + b[1]) / 2; x2m = (b[2] + b[3]) / 2
            for nb in ((b[0], x0m, b[2], x2m), (x0m, b[1], b[2], x2m), (b[0], x0m, x2m, b[3]), (x0m, b[1], x2m, b[3])):
                if CT.in_T(nb):
                    stack.append((nb, d + 1))
        if log and nbox and nbox % 2000 == 0 and ok:
            print(f'  boxes ok {nbox}, pending {len(stack)}, area {area:.4f}, worst {worst:.3e}, t={time.time()-t0:.0f}s',
                  file=log, flush=True)
        if time.time() - t0 > budget_s:
            failed = dict(reason='time budget exceeded', pending=len(stack), area_done=area)
            break
    return dict(ok=failed is None, boxes=nbox, worst_mu_bound=worst, worst_muH=worstH, failed=failed,
                max_depth=maxdepth, seconds=time.time() - t0, area=area)


def main():
    name = sys.argv[1]; eps = float(sys.argv[2]); infl = float(sys.argv[3]) if len(sys.argv) > 3 else 0.05
    margin = float(sys.argv[4]) if len(sys.argv) > 4 else 0.3
    budget = float(sys.argv[5]) if len(sys.argv) > 5 else 1700
    pp = CT.PARAMS[name]; Pa = CT.rates_arb(pp); Pf = CT.rates_float(pp)
    kE, kF = CT.kappas(pp)
    out = dict(params={k: [str(x) for x in v] if isinstance(v, tuple) else str(v) for k, v in pp.items()},
               eps_star=eps, kappa_E=str(kE), kappa_F=str(kF))
    t0 = time.time()
    rho0, _, nb0 = CT.sup_rho(Pa, CT.y_full(Pa), depth_max=5, tol=0.5)
    r0 = [eps * rho0[0] / float(kE) * (1 + 1e-9), eps * rho0[1] / float(kF) * (1 + 1e-9)]
    rho1, lo1, nb1 = CT.sup_rho(Pa, CT.y_tube(Pa, r0[0], r0[1]), depth_max=13, tol=0.25)
    rhat = [rho1[0] / float(kE) * (1 + infl), rho1[1] / float(kF) * (1 + infl)]
    out.update(rho0_upper=rho0, r0=r0, rho1_upper=rho1, rho1_lower_est=lo1, rhat=rhat,
               tube_radius=[eps * rhat[0], eps * rhat[1]])
    print(json.dumps(out), flush=True)
    pts = CT.sample_points()
    allm = [CT.float_G(Pf, a, b, rhat, eps) for (a, b) in pts]
    active = list(range(0, len(pts), max(1, len(pts) // 40)))
    rounds = []
    for rnd in range(12):
        res = None
        for it in range(40):
            res = CT.lp_weights([allm[i] for i in active], eps, margin)
            if res.status != 0:
                break
            Wt = res.x; viol = []
            for i, mats in enumerate(allm):
                wc = CT.lp_violation(Wt, mats, margin)
                if wc > 1e-9 and i not in active:
                    viol.append((wc, i))
            if not viol:
                break
            viol.sort(reverse=True); active += [i for _, i in viol[:25]]
        print(f'  round {rnd}: LP status {res.status}, active {len(active)}, samples {len(pts)}, t={time.time()-t0:.0f}s', flush=True)
        if res.status != 0:
            out['lp_status'] = int(res.status); out['verified'] = False; rounds.append(dict(lp='infeasible'))
            break
        W = [float(np.float32(w)) for w in res.x / res.x.min()]
        np.save(f'W_{name}_{eps:g}.npy', np.array(W))
        v = verify_fast(Pa, W, rhat, eps, log=sys.stdout, budget_s=budget)
        rounds.append(dict(boxes=v['boxes'], failed=v['failed'], worst=v['worst_mu_bound']))
        print('  verify:', {k: v[k] for k in ('ok', 'boxes', 'worst_mu_bound', 'failed', 'seconds')}, flush=True)
        if v['ok'] or 'box' not in (v['failed'] or {}):
            out['W'] = W; out['verify'] = v; out['verified'] = v['ok']; out['lp_status'] = 0
            break
        bx = v['failed']['box']
        new = [((bx[0] + bx[1]) / 2, (bx[2] + bx[3]) / 2), (bx[0], bx[2]), (bx[1], bx[2]), (bx[0], bx[3])]
        for (a_, b_) in new:
            if a_ + b_ <= 1:
                pts.append((a_, b_)); allm.append(CT.float_G(Pf, a_, b_, rhat, eps)); active.append(len(pts) - 1)
    out['rounds'] = rounds
    out['seconds'] = time.time() - t0
    fn = f'{name}_eps{eps:g}.json'
    json.dump(out, open(fn, 'w'), indent=1)
    print(json.dumps({k: out[k] for k in ('eps_star', 'verified', 'seconds')}), out.get('verify'), flush=True)


if __name__ == '__main__':
    main()
