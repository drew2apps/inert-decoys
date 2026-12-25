"""Computer-assisted certificate (Proposition B of THEOREM_EXPLICIT.md): for given rates and eps*, verify with
outward-rounded interval arithmetic (ival.py) that the weighted lifted l1 log-norm of the second compound of the decoupled
Jacobian is negative on the whole tube Theta(eps) for every eps in (0, eps*].

Steps (all bounds rigorous except the LP that *chooses* the weights W, which needs no rigour):
  1. rho0 = sup_{X in T, y in simplex^2} N(rho_E), N(rho_F)           -> r0 = eps* rho0 / kappa      (tube 0)
  2. rho1 = sup_{X in T, y in (h(X) + box(r0/2)) cap [0,1]} N(rho)      -> rhat = rho1 / kappa * (1+infl)
  3. weights W (24, positive) from an LP on floating-point samples
  4. for every box of an adaptive cover of T, and every vertex v of the product of the two N-unit hexagons:
        mu_W(H + eps* G1(v)) + eps*^2 ||G2(v)||_W < 0,     and     mu_W(H) <= 0,
     where G(eps, w = eps*rhat*v) = H + eps*G1(v) + eps^2*G2(v) is the lifted compound matrix.
Usage: python3 -I certify.py <name> <eps*> [infl]      (name selects a parameter set below)
Writes <name>_eps<eps*>.json with all numbers.
"""
import sys, json, time, itertools
import numpy as np
from fractions import Fraction as Fr
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from ival import IV
from model import *
from lift import *
from scipy.optimize import linprog

PARAMS = {
    # paper example (layer of the decoy DFC at the fold): irreversible binding, S_T = 85/4, c = F_T/E_T = 6/16
    'paper': dict(a=(Fr(2), Fr(1), Fr(1, 2), Fr(16)), b=(0, 0, 0, 0), k=(Fr(1), Fr(1, 4), Fr(1, 8), Fr(4)),
                  S=Fr(85, 4), c=Fr(3, 8)),
    # same rates, class shape of the fold-A layer of the decoy example: S = 85/4 - u_A, c = 6/(16 - u_A)
    'fold': dict(a=(Fr(2), Fr(1), Fr(1, 2), Fr(16)), b=(0, 0, 0, 0), k=(Fr(1), Fr(1, 4), Fr(1, 8), Fr(4)),
                 S=Fr(85, 4) - Fr(8685742456, 10 ** 9), c=Fr(6) / (16 - Fr(8685742456, 10 ** 9))),
    # an unsaturated test set (all Michaelis constants ~ S_T)
    'mild': dict(a=(Fr(1), Fr(1), Fr(1), Fr(1)), b=(Fr(1), Fr(1), Fr(1), Fr(1)), k=(Fr(1), Fr(1), Fr(1), Fr(1)),
                 S=Fr(1), c=Fr(1)),
}


def arbq(q):
    return IV(Fr(q))


def rates_arb(pp):
    return Rates([arbq(x) for x in pp['a']], [arbq(x) for x in pp['b']], [arbq(x) for x in pp['k']],
                 arbq(pp['S']), arbq(pp['c']), IV(1))


def rates_float(pp):
    return Rates([float(x) for x in pp['a']], [float(x) for x in pp['b']], [float(x) for x in pp['k']],
                 float(pp['S']), float(pp['c']), 1.0)


def kappas(pp):
    kE = min(Fr(pp['b'][0]) + pp['k'][0], Fr(pp['b'][1]) + pp['k'][1])
    kF = min(Fr(pp['b'][2]) + pp['k'][2], Fr(pp['b'][3]) + pp['k'][3])
    return kE, kF


def ball(lo, hi):
    """interval [lo, hi] (lo, hi floats, exact)."""
    return IV(lo, hi)


def box_vars(b):
    x0l, x0u, x2l, x2u = b
    X0 = ball(x0l, x0u); X2 = ball(x2l, x2u)
    t = IV(1) - X0 - X2
    X1 = ball(max(0.0, t.lo), min(1.0, t.hi))
    return X0, X2, X1


def in_T(b):
    return b[0] + b[2] <= 1.0


def up(x):
    """rigorous float upper bound of an interval (inf if not finite)."""
    if isinstance(x, float):
        return x
    if not x.is_finite():
        return float('inf')
    return x.hi


def Nabs(u1, u2):
    return abs(u1) + abs(u2) + abs(u1 + u2)


# ---------------------------------------------------------------- tube radii
def sup_rho(P, ybox_fn, depth_max=14, tol=0.02, b0=(0.0, 1.0, 0.0, 1.0)):
    """adaptive sup over X in T of (N(rho_E), N(rho_F)) with y ranging in ybox_fn(X0,X2,X1) (list of 4 intervals)."""
    best = [0.0, 0.0]
    stack = [(b0, 0, [float('inf')] * 2)]
    lower = [0.0, 0.0]
    out_boxes = 0
    while stack:
        b, d, upar = stack.pop()
        if not in_T(b):
            continue
        X0, X2, X1 = box_vars(b)
        y = ybox_fn(X0, X2, X1)
        r = rho(P, X0, X2, y, X1)
        u = [up(Nabs(r[0], r[1])), up(Nabs(r[2], r[3]))]
        # point value (lower estimate) at box corner inside T
        for mid in (((b[0] + b[1]) / 2, (b[2] + b[3]) / 2), (b[0], b[2]), (b[1], b[2]), (b[0], b[3])):
            if mid[0] + mid[1] > 1:
                continue
            Xm0, Xm2 = IV(mid[0]), IV(mid[1])
            ym = ybox_fn(Xm0, Xm2, 1 - Xm0 - Xm2)
            ym = [IV(v.mid_f()) for v in ym] if ybox_fn.__name__ == 'f' else ym
            rm = rho(P, Xm0, Xm2, ym)
            lower = [max(lower[0], Nabs(rm[0], rm[1]).lo), max(lower[1], Nabs(rm[2], rm[3]).lo)]
        improving = any(u[i] < 0.98 * upar[i] for i in range(2)) or d < 3
        if d < depth_max and improving and any(u[i] > (1 + tol) * max(lower[i], 1e-12) and u[i] > best[i] for i in range(2)):
            x0m = (b[0] + b[1]) / 2; x2m = (b[2] + b[3]) / 2
            for nb in ((b[0], x0m, b[2], x2m), (x0m, b[1], b[2], x2m), (b[0], x0m, x2m, b[3]), (x0m, b[1], x2m, b[3])):
                stack.append((nb, d + 1, u))
        else:
            best = [max(best[0], u[0]), max(best[1], u[1])]
            out_boxes += 1
    return best, lower, out_boxes


def y_full(P):
    unit = ball(0.0, 1.0)
    return lambda X0, X2, X1: [unit, unit, unit, unit]


def y_tube(P, rE, rF):
    def f(X0, X2, X1):
        h, _, _ = qss(P, X0, X2, X1)
        out = []
        for i, r in enumerate((rE / 2, rE / 2, rF / 2, rF / 2)):
            lo = max(0.0, (h[i] - r).lo)
            hi = min(1.0, (h[i] + r).hi)
            out.append(ball(lo, max(lo, hi)))
        return out
    return f


# ---------------------------------------------------------------- lifted matrices
MA, MPA = lift_matrices(IV(1))
MF, MPF = (np.array(m, float) for m in lift_matrices(1.0))
HEX = [(Fr(1, 2), Fr(0)), (Fr(0), Fr(1, 2)), (Fr(1, 2), Fr(-1, 2)), (Fr(-1, 2), Fr(0)), (Fr(0), Fr(-1, 2)),
       (Fr(-1, 2), Fr(1, 2))]
VERTS = [(e[0], e[1], f[0], f[1]) for e in HEX for f in HEX]


def lifted(J, M, Mp, z):
    return matmul(matmul(M, compound2(J, z), z), Mp, z)


def parts_lifted(P, X0, X2, X1, M, Mp, z):
    Ja, Jb, Jc, Jd = jac_parts(P, X0, X2, X1)
    H = H_struct(P, X0, X2, X1)
    Gb = lifted(Jb, M, Mp, z)
    Gc = [lifted(Jc[k], M, Mp, z) for k in range(4)]
    Gd = [lifted(Jd[k], M, Mp, z) for k in range(4)]
    return H, Gb, Gc, Gd


def combo(H, Gb, Gc, Gd, v, rhat, eps):
    """returns (H + eps*G1(v), G2(v)) with G1 = Gb + sum rhat_k v_k Gc_k, G2 = sum rhat_k v_k Gd_k."""
    n = len(H)
    A = [[H[i][j] + eps * (Gb[i][j] + sum(rhat[k] * v[k] * Gc[k][i][j] for k in range(4))) for j in range(n)]
         for i in range(n)]
    B = [[sum(rhat[k] * v[k] * Gd[k][i][j] for k in range(4)) for j in range(n)] for i in range(n)]
    return A, B


def _upz(x):
    if isinstance(x, float):
        return x
    return 0.0 if x.is_zero() else up(x)


def mu_W(G, W):
    """rigorous float upper bound of the W-weighted l1 log-norm max_c [G_cc + sum_{r!=c} W_r/W_c |G_rc|]."""
    n = len(G); best = -float('inf')
    for c in range(n):
        s = G[c][c]
        for r in range(n):
            if r != c:
                s = s + (W[r] / W[c]) * abs(G[r][c])
        best = max(best, _upz(s))
    return best


def norm_W(G, W):
    """rigorous float upper bound of the W-weighted l1 operator norm."""
    n = len(G); best = 0.0
    for c in range(n):
        s = 0 * G[0][0]
        for r in range(n):
            s = s + (W[r] / W[c]) * abs(G[r][c])
        best = max(best, _upz(s))
    return best


def _max(a, b):
    if isinstance(a, float):
        return max(a, b)
    return a.hull(b)


# ---------------------------------------------------------------- LP for weights (floating point, heuristic)
def float_G(Pf, X0, X2, rhat, eps):
    H, Gb, Gc, Gd = parts_lifted(Pf, X0, X2, None, MF.tolist(), MPF.tolist(), 0.0)
    H = np.array(H); Gb = np.array(Gb); Gc = [np.array(g) for g in Gc]; Gd = [np.array(g) for g in Gd]
    out = [H]
    for v in VERTS:
        vf = [float(x) for x in v]; rk = [rhat[0], rhat[0], rhat[1], rhat[1]]
        G1 = Gb + sum(rk[k] * vf[k] * Gc[k] for k in range(4))
        G2 = sum(rk[k] * vf[k] * Gd[k] for k in range(4))
        out.append(H + eps * G1 + eps * eps * G2)
    return out


def comparison(G):
    Gh = np.abs(G); np.fill_diagonal(Gh, np.diag(G)); return Gh


def sample_points(n_grid=24):
    g = np.unique(np.r_[0.0, np.geomspace(1e-4, 1, n_grid)])
    pts = []
    for a in g:
        for b in g:
            if a + b <= 1:
                pts.append((a, b))
            if a + b < 1 and (1 - a - b) not in (a, b):
                pass
    # points near the hypotenuse (X1 small)
    for a in np.linspace(0, 1, n_grid):
        for d in np.geomspace(1e-4, 0.3, 8):
            if a + d <= 1:
                pts.append((a, max(0.0, 1 - a - d)))
    return pts


def lp_weights(mats_list, eps, margin):
    """find W >= 1 with  sum_r W_r Ghat_rc <= -margin*|G_cc|*W_c  (row-normalised by |G_cc|) for the eps*-matrices
    and with relative margin 1e-6 for H (whose column 0 is zero and skipped).  Heuristic: rigour is in verify."""
    n = 24
    rows = []; rhs = []
    for mats in mats_list:
        for idx, G in enumerate(mats):
            Gh = comparison(G)
            for c in range(n):
                dc = abs(G[c, c])
                if dc == 0:
                    continue
                m = 1e-6 if idx == 0 else margin
                row = Gh[:, c] / dc; row[c] += m
                rows.append(row); rhs.append(0.0)
    res = linprog(np.ones(n), A_ub=np.array(rows), b_ub=np.array(rhs), bounds=[(1, 1e14)] * n, method='highs')
    return res


def lp_violation(W, mats, margin):
    """max over matrices/columns of (W^T Ghat_c / (|G_cc| W_c) + m)."""
    wc = -np.inf
    for idx, G in enumerate(mats):
        d = np.abs(np.diag(G)); ok = d > 0
        v = (W @ comparison(G))[ok] / (d[ok] * W[ok]) + (1e-6 if idx == 0 else margin)
        wc = max(wc, float(v.max()))
    return wc


# ---------------------------------------------------------------- verification
def verify(Pa, W, rhat, eps, depth_max=22, init=3, log=None, budget_s=1500):
    Wa = [IV(float(w)) for w in W]
    epsa = IV(eps)
    rh = [IV(r) for r in rhat]
    z = IV(0)
    stack = []
    n0 = 2 ** init
    for i in range(n0):
        for j in range(n0):
            b = (i / n0, (i + 1) / n0, j / n0, (j + 1) / n0)
            if in_T(b):
                stack.append((b, 0))
    nbox = 0; worst = -1e300; worstH = -1e300; t0 = time.time(); failed = None; maxdepth = 0
    while stack:
        b, d = stack.pop()
        X0, X2, X1 = box_vars(b)
        H, Gb, Gc, Gd = parts_lifted(Pa, X0, X2, X1, MA, MPA, z)
        mH = mu_W(H, Wa)
        ok = mH <= 0
        vals = []
        if ok:
            for v in VERTS:
                rv = [rh[0] * arbq(v[0]), rh[0] * arbq(v[1]), rh[1] * arbq(v[2]), rh[1] * arbq(v[3])]
                A, B = combo(H, Gb, Gc, Gd, [IV(1)] * 4, rv, epsa)
                nB = norm_W(B, Wa)
                val = up(IV(mu_W(A, Wa)) + epsa * epsa * IV(nB)) if nB < float('inf') else float('inf')
                vals.append(val)
                if not (val < 0):
                    ok = False
                    break
        if ok:
            nbox += 1
            worst = max(worst, max(vals)); worstH = max(worstH, mH)
            maxdepth = max(maxdepth, d)
        else:
            if d >= depth_max:
                failed = (b, mH, vals[-1:])
                break
            x0m = (b[0] + b[1]) / 2; x2m = (b[2] + b[3]) / 2
            for nb in ((b[0], x0m, b[2], x2m), (x0m, b[1], b[2], x2m), (b[0], x0m, x2m, b[3]), (x0m, b[1], x2m, b[3])):
                if in_T(nb):
                    stack.append((nb, d + 1))
        if log and (nbox % 200 == 0) and ok:
            print(f'  boxes ok {nbox}, pending {len(stack)}, worst {worst:.3e}, t={time.time()-t0:.0f}s', file=log, flush=True)
        if time.time() - t0 > budget_s:
            failed = ('time budget exceeded', len(stack))
            break
    return dict(ok=failed is None, boxes=nbox, worst_mu_bound=worst, worst_muH=worstH, failed=failed,
                max_depth=maxdepth, seconds=time.time() - t0)


def main():
    name = sys.argv[1]; eps = float(sys.argv[2]); infl = float(sys.argv[3]) if len(sys.argv) > 3 else 0.05
    margin = float(sys.argv[4]) if len(sys.argv) > 4 else 0.3
    pp = PARAMS[name]; Pa = rates_arb(pp); Pf = rates_float(pp)
    kE, kF = kappas(pp)
    out = dict(params={k: [str(x) for x in v] if isinstance(v, tuple) else str(v) for k, v in pp.items()},
               eps_star=eps, kappa_E=str(kE), kappa_F=str(kF))
    t0 = time.time()
    rho0, lo0, nb0 = sup_rho(Pa, y_full(Pa), depth_max=5, tol=0.5)
    r0 = [eps * rho0[0] / float(kE) * (1 + 1e-9), eps * rho0[1] / float(kF) * (1 + 1e-9)]
    rho1, lo1, nb1 = sup_rho(Pa, y_tube(Pa, r0[0], r0[1]), depth_max=13, tol=0.25)
    print(f'  rho sups done: boxes {nb0}, {nb1}, t={time.time()-t0:.0f}s', flush=True)
    rhat = [rho1[0] / float(kE) * (1 + infl), rho1[1] / float(kF) * (1 + infl)]
    out.update(rho0_upper=rho0, r0=r0, rho1_upper=rho1, rho1_lower_est=lo1, rhat=rhat,
               tube_radius=[eps * rhat[0], eps * rhat[1]])
    print(json.dumps(out), flush=True)
    # LP with cutting planes on floating-point samples
    pts = sample_points()
    allm = [float_G(Pf, a, b, rhat, eps) for (a, b) in pts]
    print(f'  {len(pts)} sample points built, t={time.time()-t0:.0f}s', flush=True)
    active = list(range(0, len(pts), max(1, len(pts) // 40)))
    for it in range(30):
        res = lp_weights([allm[i] for i in active], eps, margin)
        if res.status != 0:
            break
        W = res.x
        viol = []
        for i, mats in enumerate(allm):
            worstc = max((W @ comparison(G))[c] / W[c] + (margin * eps if idx else 0) for idx, G in enumerate(mats) for c in range(24))
            if worstc > 1e-12 and i not in active:
                viol.append((worstc, i))
        print(f'  LP iter {it}: active {len(active)}, violators {len(viol)}, t={time.time()-t0:.0f}s', flush=True)
        if not viol:
            break
        viol.sort(reverse=True); active += [i for _, i in viol[:20]]
    out['lp_status'] = int(res.status)
    if res.status != 0:
        print('LP infeasible', flush=True); out['verified'] = False
    else:
        W = res.x / res.x.min()
        W = [float(np.float32(w)) for w in W]       # round (any positive weights are admissible)
        out['W'] = W
        v = verify(Pa, W, rhat, eps, log=sys.stdout)
        out['verify'] = v; out['verified'] = v['ok']
    out['seconds'] = time.time() - t0
    fn = f'{name}_eps{eps:g}.json'
    json.dump(out, open(fn, 'w'), indent=1)
    print(json.dumps({k: out[k] for k in ('eps_star', 'verified', 'seconds')}), out.get('verify'), flush=True)


if __name__ == '__main__':
    main()
