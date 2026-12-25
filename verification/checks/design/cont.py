"""Pseudo-arclength continuation of the titration branch in D_T.

usage: python3 -I cont.py KON KD DMAX DS_MAX OUT.json
Starts from every binder-free steady state found by multistart Newton at D_T = 0 and continues
in (y, D) with Keller's arclength constraint.  At every accepted point records D, t_D (tangent
D-component, normalised tangent), sign det A, eigenvalues of A, min concentration.
"""
import sys, json, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from design_model import Model, TOT  # noqa

def newton_y(m, y, D, tol=1e-11, it=60):
    for _ in range(it):
        F = m.H(y, D)
        dy = np.linalg.solve(m.A(y, D), -F)
        lam = 1.0
        while lam > 1e-6:
            yn = y + lam * dy
            if np.all(m.x(yn, D)[:11] > 0): break
            lam /= 2
        y = yn
        if np.max(np.abs(lam * dy) / np.maximum(np.abs(y), 1e-3)) < tol:
            return y, True
    return y, np.max(np.abs(m.H(y, D))) < 1e-8

def free_states(m, ntry=6, seed=1):
    """attractors at D_T=0 by ODE integration from random positive states, polished by Newton"""
    from scipy.integrate import solve_ivp
    rng = np.random.default_rng(seed)
    out = []
    E, M, K = TOT
    for _ in range(ntry):
        fe = rng.dirichlet(np.ones(9)) * E * 0.9
        y = np.array([fe[1], fe[2], fe[3], fe[4], fe[5], fe[6], fe[7], fe[8], 0.0])
        y[2:4] *= min(1, 0.9 * M / (y[2] + y[3])); y[4:8] *= min(1, 0.9 * K / y[4:8].sum())
        sol = solve_ivp(lambda t, yy: m.H(yy, 0.0), (0, 3e5), y, method='LSODA',
                        jac=lambda t, yy: m.A(yy, 0.0), rtol=1e-9, atol=1e-9)
        ys, ok = newton_y(m, sol.y[:, -1], 0.0)
        if ok and not any(np.allclose(ys, o, rtol=1e-7, atol=1e-7) for o in out):
            out.append(ys)
    return out

def free_states_newton(m, ntry=4000, seed=1):
    rng = np.random.default_rng(seed)
    out = []
    E, M, K = TOT
    for _ in range(ntry):
        # random positive core: sample fractions
        fe = rng.dirichlet(np.ones(9)) * E      # ERK pools M..M_MKP3 (excluding XZ)
        # need MEK, MKP pools consistent: M_MAPKK, Mp_MAPKK <= MEK ; MKP complexes <= MKP
        y = np.array([fe[1], fe[2], fe[3], fe[4], fe[5], fe[6], fe[7], fe[8], 0.0])
        y[2:4] *= min(1, 0.95 * M / max(y[2] + y[3], 1e-9))
        s = y[4] + y[5] + y[6] + y[7]
        y[4:8] *= min(1, 0.95 * K / max(s, 1e-9))
        if np.any(m.x(y, 0.0)[:11] <= 0): continue
        try:
            ys, ok = newton_y(m, y, 0.0)
        except np.linalg.LinAlgError:
            continue
        if not ok or np.any(m.x(ys, 0.0)[:11] <= 0) or abs(ys[8]) > 1e-9: continue
        if not any(np.allclose(ys, o, rtol=1e-7, atol=1e-7) for o in out):
            out.append(ys)
    return out

def jac(m, u):
    y, D = u[:9], u[9]
    return np.hstack([m.A(y, D), m.HD(y, D)[:, None]])

def tangent(m, u, tprev=None):
    J = jac(m, u)
    _, _, Vt = np.linalg.svd(J)
    t = Vt[-1]
    if tprev is not None:
        if t @ tprev < 0: t = -t
    elif t[9] < 0: t = -t
    return t

def corrector(m, up, t, tol=1e-11):
    u = up.copy()
    for _ in range(30):
        y, D = u[:9], u[9]
        F = np.concatenate([m.H(y, D), [t @ (u - up)]])
        Jb = np.vstack([jac(m, u), t])
        du = np.linalg.solve(Jb, -F)
        u = u + du
        if np.max(np.abs(du) / np.maximum(np.abs(u), 1.0)) < tol:
            return u, True
    return u, False

def info(m, u, t):
    y, D = u[:9], u[9]
    A = m.A(y, D)
    ev = np.linalg.eigvals(A)
    sgn, _ = np.linalg.slogdet(A)
    x = m.x(y, D)
    return dict(D=float(D), tD=float(t[9]), sdet=int(sgn), ev=[[float(e.real), float(e.imag)] for e in ev],
                xmin=float(x.min()), y=[float(v) for v in y])

def classify(ev):
    ev = np.array([complex(*e) for e in ev])
    tol = 1e-9
    preal = int(np.sum((np.abs(ev.imag) <= tol * np.maximum(1, np.abs(ev.real))) & (ev.real > 0)))
    pcx = int(np.sum((np.abs(ev.imag) > tol * np.maximum(1, np.abs(ev.real))) & (ev.real > 0)))
    return preal, pcx

def run(kon, Kd, Dmax, dsmax, ds0=0.5):
    m = Model(kon, Kd)
    branches = []
    for y0 in free_states(m):
        u = np.concatenate([y0, [0.0]])
        t = tangent(m, u)
        pts = [info(m, u, t)]
        ds = ds0
        while u[9] < Dmax and u[9] > -1e-9 and len(pts) < 200000:
            up = u + ds * t
            un, ok = corrector(m, up, t)
            if ok:
                tn = tangent(m, un, t)
                x = m.x(un[:9], un[9])
                cosang = float(tn @ t)
                if cosang < 0.995 and ds > 1e-6:
                    ds /= 2; continue
                if np.any(x <= 0):
                    pts.append(dict(stop='positivity', D=float(un[9]))); break
                u, t = un, tn
                pts.append(info(m, u, t))
                if cosang > 0.9999: ds = min(ds * 1.3, dsmax)
            else:
                ds /= 2
                if ds < 1e-9:
                    pts.append(dict(stop='ds underflow', D=float(u[9]))); break
        branches.append(dict(y0=[float(v) for v in y0], ev0=pts[0]['ev'], pts=pts))
    return branches

if __name__ == '__main__':
    kon, Kd, Dmax, dsmax, out = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), sys.argv[5]
    br = run(kon, Kd, Dmax, dsmax)
    for b in br:
        P = [p for p in b['pts'] if 'ev' in p]
        print('branch from y0 (Mp,Mpp)=', b['y0'][:2], 'stable0=', classify(b['ev0']), 'npts', len(P),
              'Dend', P[-1]['D'], b['pts'][-1].get('stop', ''))
        prev = None
        for p in P:
            c = classify(p['ev']) + (p['sdet'], p['tD'] > 0)
            if c != prev:
                print('   D=%.4f tD=%.4f sdet=%+d  #pos real=%d  #pos complex=%d' % (p['D'], p['tD'], p['sdet'], c[0], c[1]))
                prev = c
        print('   min tD on branch = %.4f ; min xmin = %.3f' % (min(p['tD'] for p in P), min(p['xmin'] for p in P)))
    json.dump(dict(kon=kon, Kd=Kd, branches=br), open(out, 'w'))
