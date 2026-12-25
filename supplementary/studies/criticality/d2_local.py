"""D2 study, second implementation (shares no code with exact_pub / msolve): local analysis at the published positive
steady states (exploration, floating point in mpmath, computed).

For each model with exact n_pos >= 1 (L11 exact_counts.json):
 - own builder: f(x) = sum_j nu_j k_j x^alpha_j (reactions with k = 0 dropped), N = stoichiometric matrix of the kept
 reactions, Q = orthonormal basis of im N (SVD), W = basis of the left kernel, T = W x0.
 - refine each L11 point (8 digits) by Newton on G(x) = [Q^T f(x); W x - T] at 60 digits; record residual.
 - J_S = Q^T J Q (Jacobian restricted to the stoichiometric subspace); eigenvalues; stability.
 - sensitivity S = d log x* / d log k = -diag(1/x) Q J_S^{-1} Q^T F_k, F_k[:, j] = nu_j k_j x^alpha_j.
 Singular values of S (sloppiness spectrum).
 - linear fold distance d_lin = |mu| / ||d mu / d log k||_2, mu = real eigenvalue of J_S closest to 0, derivative by
 central differences in log k with the steady state re-solved by Newton (invariant under uniform scaling of k).
usage: python3 -I d2_local.py extraction.json exact_counts.json out.json
"""
import json, sys, math
from fractions import Fraction as Fr
import mpmath as mp
import numpy as np

mp.mp.dps = 60

def setup(m):
    n = len(m['species'])
    R = [rx for rx in m['reactions'] if Fr(rx['k']) != 0]
    A = [[int(rx['alpha'].get(str(i), 0)) for i in range(n)] for rx in R]
    Nu = [[Fr(rx['nu'].get(str(i), 0)) for i in range(n)] for rx in R]
    K = [Fr(rx['k']) for rx in R]
    N = np.array([[float(c) for c in row] for row in Nu]).T  # n x r
    U, s, Vt = np.linalg.svd(N)
    rk = int((s > 1e-10 * s[0]).sum())
    Q = mp.matrix(U[:, :rk].tolist())
    W = mp.matrix(U[:, rk:].T.tolist()) if rk < n else None
    x0 = [mp.mpf(Fr(v).numerator) / Fr(v).denominator for v in m['init']]
    T = (W * mp.matrix(x0)) if W is not None else None
    return dict(n=n, A=A, Nu=Nu, K=[mp.mpf(k.numerator) / k.denominator for k in K], Q=Q, W=W, T=T, rk=rk)

def mon(x, a):
    p = mp.mpf(1)
    for xi, e in zip(x, a):
        if e: p *= xi ** e
    return p

def f_and_J(S, x, K):
    n = S['n']; f = mp.matrix(n, 1); J = mp.matrix(n, n); Fk = mp.matrix(n, len(K))
    for j, (a, nu, k) in enumerate(zip(S['A'], S['Nu'], K)):
        v = k * mon(x, a)
        for i in range(n):
            if nu[i]:
                c = mp.mpf(nu[i].numerator) / nu[i].denominator
                f[i] += c * v; Fk[i, j] = c * v
                for l in range(n):
                    if a[l]: J[i, l] += c * v * a[l] / x[l]
    return f, J, Fk

def G(S, x, K):
    f, J, Fk = f_and_J(S, x, K)
    Q, W = S['Q'], S['W']
    g = Q.T * f; DG = Q.T * J
    if W is not None:
        g = mp.matrix(list(g) + list(W * mp.matrix(x) - S['T']))
        DG = mp.matrix([[DG[i, j] for j in range(S['n'])] for i in range(DG.rows)] +
                       [[W[i, j] for j in range(S['n'])] for i in range(W.rows)])
    return g, DG, f, J, Fk

def newton(S, x, K, it=60):
    x = mp.matrix(x)
    for _ in range(it):
        g, DG, *_ = G(S, list(x), K)
        # Newton in log coordinates keeps positivity
        D = DG * mp.diag(list(x))
        try: dy = mp.lu_solve(D, -g)
        except ZeroDivisionError: return None, mp.inf
        dy = mp.matrix([max(min(v, 2), -2) for v in dy])
        x = mp.matrix([xi * mp.e ** di for xi, di in zip(x, dy)])
        if mp.norm(dy, mp.inf) < mp.mpf(10) ** (-45): break
    g, *_ = G(S, list(x), K)
    scale = max(mp.norm(f_and_J(S, list(x), K)[2], mp.inf), mp.mpf(10) ** -300)
    return list(x), mp.norm(g, mp.inf) / scale

def restricted(S, x, K):
    f, J, Fk = f_and_J(S, x, K)
    Q = S['Q']
    JS = Q.T * J * Q
    return JS, J, Fk

def mu_closest(JS):
    ev = mp.eig(JS, left=False, right=False)
    real = [e for e in ev if abs(mp.im(e)) <= mp.mpf(10) ** -30 * (1 + abs(e))]
    if not real: return None, ev
    return mp.re(min(real, key=lambda e: abs(e))), ev

def analyse(m, pts):
    S = setup(m); out = []
    for p in pts:
        x0 = [mp.mpf(s.strip('[]').split('+/-')[0]) for s in p]
        x, res = newton(S, x0, S['K'])
        if x is None or not all(xi > 0 for xi in x) or res > mp.mpf(10) ** -30:
            out.append({'status': 'newton_failed', 'res': float(res)}); continue
        JS, J, Fk = restricted(S, x, S['K'])
        mu, ev = mu_closest(JS)
        detJS = mp.det(JS)
        sol = mp.inverse(JS) * (S["Q"].T * Fk)
        Sens = -(mp.diag([1 / xi for xi in x]) * S['Q'] * sol)
        sv = sorted([float(v) for v in mp.svd_r(Sens, compute_uv=False)], reverse=True)
        stable = all(mp.re(e) < 0 for e in ev)
        rec = {'status': 'ok', 'res': float(res), 'stable': bool(stable), 'det_sign': int(mp.sign(detJS)),
               'eig': [complex(e) for e in ev], 'sv': sv, 'mu': None if mu is None else float(mu), 'max_shift': float(max(abs(mp.log(a / b)) for a, b in zip(x, x0)))}
        if mu is not None:
            h = mp.mpf(10) ** -8; grad = []
            for j in range(len(S['K'])):
                vals = []
                for sgn in (1, -1):
                    K2 = list(S['K']); K2[j] = K2[j] * mp.e ** (sgn * h)
                    x2, r2 = newton(S, x, K2, 20)
                    m2, _ = mu_closest(restricted(S, x2, K2)[0])
                    vals.append(m2)
                grad.append((vals[0] - vals[1]) / (2 * h) if None not in vals else mp.nan)
            gn = mp.sqrt(sum(g ** 2 for g in grad))
            rec['dlin'] = float(abs(mu) / gn) if gn > 0 else None
            rec['dlin_dir'] = [float(g / gn) for g in grad] if gn > 0 else None
        out.append(rec)
    return out

if __name__ == '__main__':
    X = json.load(open(sys.argv[1])); E = json.load(open(sys.argv[2])); res = {}
    ids = sys.argv[4].split(',') if len(sys.argv) > 4 else sorted(E)
    for mid in ids:
        e = E[mid]
        if e.get('status') != 'ok' or e.get('n_pos', 0) < 1: continue
        try: res[mid] = analyse(X[mid], e['positive_points'])
        except Exception as ex: res[mid] = [{'status': 'error', 'err': repr(ex)[:200]}]
        print(mid, [(r.get('status'), r.get('stable'), r.get('dlin'), len(r.get('sv', []))) for r in res[mid]], flush=True)
        json.dump(res, open(sys.argv[3], 'w'), default=lambda z: [z.real, z.imag] if isinstance(z, complex) else str(z))
