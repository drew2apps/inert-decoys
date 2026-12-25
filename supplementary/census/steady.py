"""Positive steady states at the published rate constants and published totals.

Search (floating point, untrusted): ODE integration from many starts in the class, plus damped Newton from random
starts. Certification (rigorous): Krawczyk test in ball arithmetic (python-flint arb) on the square system
 G(x) = ( f_i(x) for non-pivot i ; W x - T ), k and T exact rationals,
which proves that a box holds exactly one zero of G; an enclosure of the reduced Jacobian's eigenvalues then gives
stability. `census/verify.py` repeats the Krawczyk test with mpmath interval arithmetic (independent library)."""
from fractions import Fraction as Fr
import numpy as np
import flint
from flint import arb, arb_mat, acb_mat
from scipy.integrate import solve_ivp
from scipy.optimize import linprog


def class_data(net):
    """(W, piv, T) with T = W x0 exact; None if a published initial value is missing."""
    W, piv = net.conservation()
    if any(v is None for v in net.x0):
        return None
    T = [sum((W[a][i] * net.x0[i] for i in range(net.n) if W[a][i]), Fr(0)) for a in range(len(W))]
    return W, piv, T


def class_meets_orthant(net, W, T):
    """LP: is there x > 0 with W x = T ?"""
    if not W:
        return True
    Wf = np.array([[float(c) for c in row] for row in W]); n = net.n
    Tf = np.array([float(t) for t in T])
    sc = max(np.abs(Tf).max(), 1e-300)
    res = linprog(np.r_[np.zeros(n), -1.0], A_eq=np.c_[Wf, np.zeros(len(W))], b_eq=Tf / sc,
                  A_ub=np.c_[-np.eye(n), np.ones(n)], b_ub=np.zeros(n), bounds=[(0, None)] * n + [(None, 1)],
                  method='highs')
    return bool(res.status == 0 and res.x[-1] > 1e-12)


def sample_in_class(Wf, Tf, n, rng, x0):
    """random positive point of the class: LP projection of a random log-uniform target"""
    if Wf.size == 0:
        base = np.where(x0 > 0, x0, max(x0.max(), 1.0))
        return base * np.exp(rng.uniform(-4, 4, n))
    scale = max(float(np.abs(x0).max()), 1e-12)
    tgt = scale * np.exp(rng.uniform(-6, 1, n))
    c = np.r_[np.zeros(n), 1 / tgt]
    A_ub = np.block([[np.eye(n), -np.eye(n)], [-np.eye(n), -np.eye(n)]]); b_ub = np.r_[tgt, -tgt]
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=np.c_[Wf, np.zeros_like(Wf)], b_eq=Tf,
                  bounds=[(1e-9 * scale, None)] * n + [(0, None)] * n, method='highs')
    return res.x[:n] if res.status == 0 else None


class Sys:
    def __init__(self, net, W, piv, T, k=None):
        self.net = net; self.n, self.r = net.n, net.r
        Y, N, kf = net.arrays()
        self.Y, self.N = Y, N
        self.k = kf if k is None else np.array([float(c) for c in k])
        self.kq = net.k if k is None else k
        self.W, self.piv, self.T = W, piv, T
        self.Wf = np.array([[float(c) for c in row] for row in W]).reshape(len(W), net.n)
        self.Tf = np.array([float(t) for t in T])
        self.nonpiv = [i for i in range(net.n) if i not in set(piv)]
        self.Yint = Y.astype(int)

    def f(self, x):
        return self.N @ (self.k * np.prod(np.maximum(x, 0)[:, None] ** self.Y, axis=0))

    def jac(self, x):
        xs = np.where(x > 0, x, 1e-300)
        v = self.k * np.prod(xs[:, None] ** self.Y, axis=0)
        return self.N @ (v[:, None] * (self.Y.T / xs[None, :]))

    def G(self, x):
        g = self.f(x)
        for a, p in enumerate(self.piv):
            g[p] = self.Wf[a] @ x - self.Tf[a]
        return g

    def JG(self, x):
        J = self.jac(x)
        for a, p in enumerate(self.piv):
            J[p] = self.Wf[a]
        return J

    def newton(self, x, iters=60):
        for _ in range(iters):
            try:
                dx = np.linalg.solve(self.JG(x), -self.G(x))
            except np.linalg.LinAlgError:
                return None
            t = 1.0
            while t > 1e-6 and np.any(x + t * dx <= 0):
                t /= 2
            x = x + t * dx
            if np.max(np.abs(dx) / np.maximum(np.abs(x), 1e-300)) < 1e-13:
                break
        if not np.all(np.isfinite(x)) or np.any(x <= 0):
            return None
        # accept only genuine approximate zeros (a damped iteration can stall with tiny steps)
        v = self.k * np.prod(x[:, None] ** self.Y, axis=0)
        scale = np.abs(self.N) @ v
        for a, p in enumerate(self.piv):
            scale[p] = np.abs(self.Wf[a]) @ x + abs(self.Tf[a])
        if np.max(np.abs(self.G(x)) / (scale + 1e-300)) > 1e-8:
            return None
        return x

    # ----- rigorous part (arb) -----
    def krawczyk(self, xf, rel=1e-7, prec=200):
        """Refine xf in high precision; return dict(center, radius, ok) where ok means: the box
        [c_i (1-rel), c_i (1+rel)] provably contains exactly one zero of G."""
        ctx = flint.ctx; old = ctx.prec; ctx.prec = prec
        try:
            n, r = self.n, self.r
            kq = [arb(flint.fmpq(c.numerator, c.denominator)) for c in self.kq]
            Tq = [arb(flint.fmpq(c.numerator, c.denominator)) for c in self.T]
            Nq = [[(j, arb(flint.fmpq(self.net.Nm[i][j].numerator, self.net.Nm[i][j].denominator)))
                   for j in range(r) if self.net.Nm[i][j] != 0] for i in range(n)]
            Wq = [[(i, arb(flint.fmpq(c.numerator, c.denominator))) for i, c in enumerate(row) if c != 0] for row in self.W]
            prow = {p: a for a, p in enumerate(self.piv)}
            Yi = self.Yint

            def FJ(X, want_J=True):
                mon = []
                for j in range(r):
                    m = kq[j]
                    for i in range(n):
                        e = int(Yi[i, j])
                        if e:
                            m = m * X[i] ** e
                    mon.append(m)
                F = []
                for i in range(n):
                    if i in prow:
                        a = prow[i]; acc = -Tq[a]
                        for l, c in Wq[a]:
                            acc = acc + c * X[l]
                    else:
                        acc = arb(0)
                        for j, c in Nq[i]:
                            acc = acc + c * mon[j]
                    F.append(acc)
                if not want_J:
                    return F, None
                J = arb_mat(n, n)
                dm = {}
                for j in range(r):
                    for l in range(n):
                        e = int(Yi[l, j])
                        if e:
                            m = kq[j] * e
                            for i in range(n):
                                ee = int(Yi[i, j]) - (1 if i == l else 0)
                                if ee:
                                    m = m * X[i] ** ee
                            dm[(j, l)] = m
                for i in range(n):
                    if i in prow:
                        for l, c in Wq[prow[i]]:
                            J[i, l] = c
                    else:
                        for j, c in Nq[i]:
                            for l in range(n):
                                if (j, l) in dm:
                                    J[i, l] = J[i, l] + c * dm[(j, l)]
                return F, J

            y = [arb(float(v)) for v in xf]
            for _ in range(12):                                   # high-precision Newton on midpoints
                F, J = FJ(y)
                try:
                    dx = J.mid().solve(arb_mat(n, 1, [f.mid() for f in F]))
                except ZeroDivisionError:
                    return dict(ok=False, why='singular')
                y = [(y[i] - dx[i, 0]).mid() for i in range(n)]
            if any(not (v > 0) for v in y):
                return dict(ok=False, why='nonpositive')
            Fy, Jy = FJ(y)
            try:
                C = Jy.mid().inv().mid()
            except ZeroDivisionError:
                return dict(ok=False, why='singular')
            X = [v * arb(1, rel) for v in y]
            _, JX = FJ(X)
            A = arb_mat(n, n, [1 if i == j else 0 for i in range(n) for j in range(n)]) - C * JX
            CF = C * arb_mat(n, 1, Fy)
            dX = arb_mat(n, 1, [X[i] - y[i] for i in range(n)])
            K = A * dX
            ok = True
            for i in range(n):
                Ki = y[i] - CF[i, 0] + K[i, 0]
                if not X[i].contains_interior(Ki):
                    ok = False; break
            out = dict(ok=ok, center=[v.str(40, radius=False) for v in y], rel=rel)
            if ok:
                # stability: enclosure of the eigenvalues of the reduced Jacobian on the box
                out.update(self._stability(JX))
            return out
        finally:
            ctx.prec = old

    def _stability(self, JX):
        """JX: interval Jacobian of G on the box (pivot rows = W). The reduced Jacobian in the non-pivot coordinates
        is J_II - J_IP W_PI (W is in reduced echelon form: W = [I at pivots | W_PI])."""
        n = self.n; I = self.nonpiv; P = self.piv; s = len(I)
        if s == 0:
            return dict(stability='trivial')
        # rebuild f-rows for non-pivot i only (they are rows of JX)
        Jr = arb_mat(s, s)
        for a, i in enumerate(I):
            for b, l in enumerate(I):
                acc = JX[i, l]
                for t, p in enumerate(P):
                    c = self.W[t][l]
                    if c != 0:
                        acc = acc - JX[i, p] * arb(flint.fmpq(c.numerator, c.denominator))
                Jr[a, b] = acc
        try:
            ev = acb_mat(Jr).eig(multiple=True)
        except Exception:
            try:
                ev = acb_mat(Jr.mid()).eig()
                mx = max(float(e.real.mid()) for e in ev)
                return dict(stability='stable(numeric)' if mx < 0 else 'unstable(numeric)', max_re=mx)
            except Exception:
                return dict(stability='unknown')
        res = [e.real for e in ev]
        mx = max(float(e.upper()) for e in res)
        if all(e < 0 for e in res):
            st = 'stable'
        elif any(e > 0 for e in res):
            st = 'unstable'
        else:
            st = 'undecided'
        return dict(stability=st, max_re=mx, n_pos=sum(1 for e in res if e > 0))


def find_steady_states(net, ntraj=60, nnewton=200, seed=1, tend=1e7, k=None, T=None, budget=None, per_traj=4.0):
    import time
    t0 = time.time()
    cd = class_data(net)
    if cd is None:
        return dict(status='no_initial_values')
    W, piv, T0 = cd
    T = T0 if T is None else T
    if not class_meets_orthant(net, W, T):
        return dict(status='class_on_boundary')
    S = Sys(net, W, piv, T, k)
    rng = np.random.default_rng(seed)
    x0 = np.array([float(v) for v in net.x0]); n = net.n
    cands = []; boundary = []; stats = dict(not_converged=0, to_boundary=0, to_positive=0)

    def add(x):
        if x is None:
            return
        x = S.newton(np.array(x, float))
        if x is None or x.min() < 1e-14 * x.max() or x.max() < 1e-12 * max(np.abs(x0).max(), 1e-300):
            return
        if all(np.max(np.abs(np.log(x) - np.log(c))) > 1e-6 for c in cands):
            cands.append(x)

    starts = []
    if np.all(x0 > 0):
        starts.append(x0)
    for _ in range(ntraj):
        s = sample_in_class(S.Wf, S.Tf, n, rng, x0)
        if s is not None:
            starts.append(s)
    for s in starts:
        if budget and time.time() - t0 > budget * 0.6:
            break
        tstart = time.time()

        def fguard(t, x):
            if time.time() - tstart > per_traj:
                raise TimeoutError
            return S.f(x)
        try:
            sol = solve_ivp(fguard, (0, tend), s, method='LSODA', jac=lambda t, x: S.jac(x), rtol=1e-9,
                            atol=1e-13 * max(1e-300, np.abs(s).max()), t_eval=[tend / 2, tend])
            xe = sol.y[:, -1]; xh = sol.y[:, 0]
        except TimeoutError:
            stats['slow'] = stats.get('slow', 0) + 1; continue
        except Exception:
            stats['not_converged'] += 1; continue
        if not np.all(np.isfinite(xe)) or sol.status != 0:
            stats['not_converged'] += 1; continue
        xe = np.maximum(xe, 0)
        if S.Wf.size and np.max(np.abs(S.Wf @ xe - S.Tf)) > 1e-6 * max(np.abs(S.Wf @ np.abs(xe)).max(), np.abs(S.Tf).max(), 1e-300):
            stats['integration_failed'] = stats.get('integration_failed', 0) + 1; continue
        # converged if the state did not move over the second half of the integration window
        if np.max(np.abs(xe - np.maximum(xh, 0)) / (np.abs(xe) + 1e-9 * max(np.abs(xe).max(), 1e-300))) > 1e-4:
            stats['not_converged'] += 1; continue
        zero = xe < 1e-9 * xe.max() if xe.max() > 0 else np.ones(n, bool)
        if zero.any():
            stats['to_boundary'] += 1
            key = tuple(zero)
            pos = np.where(zero, 1.0, xe)
            if all(not (b[0] == key and np.max(np.abs(np.log(pos) - np.log(b[1]))) < 1e-3) for b in boundary):
                boundary.append((key, pos, xe))
        else:
            stats['to_positive'] += 1
            add(xe)
    for i in range(nnewton):
        if budget and time.time() - t0 > budget:
            break
        s = sample_in_class(S.Wf, S.Tf, n, rng, x0)
        if s is not None:
            add(s)
    out = []
    for x in cands:
        c = S.krawczyk(x)
        c['x'] = [float(v) for v in x]
        if c.get('ok'):
            # the Krawczyk step re-centres by Newton: two candidates can certify the SAME zero. Count zeros, not candidates.
            cen = [float(v) for v in c['center']]
            if any(o.get('ok') and max(abs(a - b) / max(abs(a), abs(b), 1e-300) for a, b in
                                       zip(cen, [float(v) for v in o['center']])) < 1e-6 for o in out):
                continue
        out.append(c)
    return dict(status='ok', n_candidates=len(cands), states=out, sim=stats,
                boundary_attractors=[[float(v) for v in b[2]] for b in boundary],
                T=[str(t) for t in T], n_cert=sum(1 for c in out if c.get('ok')),
                n_stable=sum(1 for c in out if c.get('ok') and c.get('stability') == 'stable'))
