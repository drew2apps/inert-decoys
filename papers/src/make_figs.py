#!/usr/bin/env python3
"""Reproduce the figures of the paper (figs/*.pdf, figs/*.png) and figs/fig_numbers.json.

All curves are double-precision computations (root finding, eigenvalues, ODE integration). The only certified
numbers used are constants copied from the certificates (fold values, fold signs, enclosures); each is named
CERT_* below, and the captions say which marks are certified.

Usage:  python3 -I make_figs.py          (about one minute on one core; memory well below 1 GB)
Needs:  numpy, scipy, matplotlib.  Data: figs/data/locus2_Mp_MAPKK_1.6e+0{4,5}.json (Hopf loci of the
        ERK2/MEK1/MKP3 design study, numerical continuation, copied unchanged from the repository).
"""
import json
import os

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(HERE, "figs")
DATA = os.path.join(FIG, "data")
os.makedirs(FIG, exist_ok=True)

# ---------------------------------------------------------------- certified constants (from the certificates)
CERT_U1 = 6.835755359371421956      # fold value u_1 (degree-11 factor), Prop. landing
CERT_U2 = 8.685742456001014337      # fold value u_2
CERT_XI1, CERT_XI2 = 1.0874138, 2.4684070   # xi = [MpE] at the folds (Cor. wedge)
CERT_W_ME = (+0.3206118684, -0.0204644075)   # w_ME at (F1, F2)
CERT_W_MPE = (-0.0250417870, +0.0046154024)  # w_MpE at (F1, F2)
CERT_UL, CERT_UM, CERT_UH = 0.943770067808, 8.644752470502, 10.989927753377  # ME full equilibria
CERT_UF = 5.059101233935            # MppF full equilibrium
CERT_PERIOD = (9146.186, 9146.782)  # validated orbit, eps = 1/100
CERT_DT = {1.6e5: (9109.912548353785, 9603.419832847023), 1.6e4: (6604.165915971151, 7653.562071533945)}
CERT_KD = {1.6e5: 5.66, 1.6e4: 2.395}

# ---------------------------------------------------------------- the example (irreversible DFC)
# rate constants (a1,k1,a2,k2,a3,l2,a4,l1)
A1, K1, A2, K2, A3, L2, A4, L1 = 2.0, 1.0, 1.0, 0.25, 0.5, 0.125, 16.0, 4.0
KON0, KOFF0, ZT = 1 / 148, 1 / 74, 16.0
ST, ET, FT = 85 / 4, 16.0, 6.0

NUMBERS = {}


def steady_from_pEF(p, E, F):
    """Steady state of the decoy-free DFC with these rates, from free Mp = p, E, F (all fluxes balanced)."""
    MpF = A4 * p * F / L1
    MpE = A2 * p * E / K2
    ME = L1 * MpF / K1
    M = K1 * ME / (A1 * E)
    MppF = K2 * MpE / L2
    Mpp = L2 * MppF / (A3 * F)
    return dict(M=M, Mp=p, Mpp=Mpp, E=E, F=F, ME=ME, MpE=MpE, MppF=MppF, MpF=MpF)


def totals(s):
    S = s["M"] + s["Mp"] + s["Mpp"] + s["ME"] + s["MpE"] + s["MppF"] + s["MpF"]
    return S, s["E"] + s["ME"] + s["MpE"], s["F"] + s["MppF"] + s["MpF"]


def kinase_layer_curve(n=1500):
    """Critical set of a slow decoy on ME or MpE: layer totals (S_T-u, E_T-u, F_T). Graph over xi=[MpE] in (0,3)."""
    out = []
    for xi in np.linspace(1e-4, 3 - 1e-4, n):
        # E = xi K2/(A2 p);  F from the F law;  u from the E law;  root of the S law in p
        def parts(p):
            E = xi * K2 / (A2 * p)
            F = (FT - (K2 / L2) * xi) / (1 + A4 * p / L1)
            return E, F

        def g(lp):
            p = np.exp(lp)
            E, F = parts(p)
            s = steady_from_pEF(p, E, F)
            S, Et, _ = totals(s)
            u = ET - Et
            return S - (ST - u)
        grid = np.linspace(-25, 12, 400)
        vals = [g(x) for x in grid]
        roots = [brentq(g, grid[i], grid[i + 1], xtol=1e-14)
                 for i in range(len(grid) - 1) if np.sign(vals[i]) != np.sign(vals[i + 1])]
        if len(roots) != 1:
            raise RuntimeError("critical set not a graph over xi at %g (%d roots)" % (xi, len(roots)))
        p = np.exp(roots[0])
        E, F = parts(p)
        s = steady_from_pEF(p, E, F)
        s["u"] = ET - totals(s)[1]
        s["xi"] = xi
        out.append(s)
    return out


def mppf_layer_curve(n=240, umax=5.6):
    """Critical set of a slow decoy on MppF: layer totals (S_T-u, E_T, F_T-u); one branch on [0, 51/10]."""
    out = []
    for u in np.linspace(0.0, umax, n):
        def gg(lp, lE):
            p, E = np.exp(lp), np.exp(lE)
            # F from the F law: F + MppF + MpF = FT - u
            F = (FT - u - (K2 / L2) * A2 * p * E / K2) / (1 + A4 * p / L1)
            if F <= 0:
                return None
            s = steady_from_pEF(p, E, F)
            S, Et, _ = totals(s)
            return s, S - (ST - u), Et - ET
        # solve the E law for E at given p (monotone), then the S law in p
        def S_res(lp):
            def e_res(lE):
                r = gg(lp, lE)
                return 1e6 if r is None else r[2]
            lo, hi = -30, np.log(ET)
            if e_res(lo) * e_res(hi) > 0:
                return np.nan, None
            lE = brentq(e_res, lo, hi, xtol=1e-14)
            r = gg(lp, lE)
            return (np.nan, None) if r is None else (r[1], r[0])
        grid = np.linspace(-20, 6, 300)
        vals = [S_res(x)[0] for x in grid]
        roots = []
        for i in range(len(grid) - 1):
            if np.isfinite(vals[i]) and np.isfinite(vals[i + 1]) and np.sign(vals[i]) != np.sign(vals[i + 1]):
                roots.append(brentq(lambda x: S_res(x)[0], grid[i], grid[i + 1], xtol=1e-13))
        if len(roots) != 1:
            raise RuntimeError("MppF layer: %d steady states at u=%g" % (len(roots), u))
        s = S_res(roots[0])[1]
        s["u"] = u
        out.append(s)
    return out


def w_of(s, X, Z=ZT, kon=KON0, koff=KOFF0):
    return kon * s[X] * (Z - s["u"]) - koff * s["u"]


def fig_mechanism(curve, curveF):
    u = np.array([s["u"] for s in curve])
    xi = np.array([s["xi"] for s in curve])
    mpp = np.array([s["Mpp"] for s in curve])
    du = np.gradient(u, xi)
    stable = du < 0                      # du/dxi = -p0/r0 with r0 > 0 for X = MpE: stable iff du/dxi < 0
    i1 = int(np.argmin(np.where(xi < 1.8, u, np.inf)))
    i2 = int(np.argmax(np.where(xi > 1.8, u, -np.inf)))
    NUMBERS["fold_u_numeric"] = [float(u[i1]), float(u[i2])]
    NUMBERS["fold_xi_numeric"] = [float(xi[i1]), float(xi[i2])]
    NUMBERS["w_MpE_folds_numeric"] = [float(w_of(curve[i1], "MpE")), float(w_of(curve[i2], "MpE"))]
    NUMBERS["w_ME_folds_numeric"] = [float(w_of(curve[i1], "ME")), float(w_of(curve[i2], "ME"))]

    fig, axs = plt.subplots(1, 3, figsize=(11.0, 3.6), gridspec_kw=dict(width_ratios=[1, 1, 0.8]))
    for ax, X, title in ((axs[0], "MpE", r"(a) decoy on $\mathrm{M_pE}$"), (axs[1], "ME", r"(b) decoy on $\mathrm{ME}$")):
        w = np.array([w_of(s, X) for s in curve])
        for mask, ls in ((stable & (xi < 1.8), "-"), (stable & (xi > 1.8), "-"), (~stable, "--")):
            ax.plot(np.where(mask, u, np.nan), np.where(mask, mpp, np.nan), ls, color="0.25", lw=1.6)
        # arrows of the slow flow du/dtau = w on the attracting arcs
        for idx in list(range(40, len(curve) - 40, 75)):
            if not stable[idx] or abs(w[idx]) < 1e-3 or not (0.3 < u[idx] < 12.2):
                continue
            j = idx + int(8 * np.sign(w[idx] * du[idx]))      # move along the curve in the direction of u' = eps w
            ax.annotate("", xy=(u[j], mpp[j]), xytext=(u[idx], mpp[idx]),
                        arrowprops=dict(arrowstyle="-|>", mutation_scale=14,
                                        color="tab:blue" if X == "MpE" else "tab:orange", lw=1.6))
        # equilibria of the full system: zeros of w on the critical set
        sgn = np.sign(w)
        for j in range(len(w) - 1):
            if sgn[j] != sgn[j + 1]:
                ax.plot(u[j], mpp[j], "o", ms=6, mfc="w" if not stable[j] else "k", mec="k", zorder=5)
        for k, (uf, xif) in enumerate(((CERT_U1, CERT_XI1), (CERT_U2, CERT_XI2))):
            jj = int(np.argmin(np.abs(xi - xif)))
            ax.plot(uf, mpp[jj], "D", color="tab:red", ms=6, zorder=6)
        if X == "MpE":
            # tangential zero of w at the example state u = 8, xi = 2 (the Bogdanov-Takens point at eps = 1)
            j8 = int(np.argmin(np.abs(xi - 2.0)))
            ax.plot(u[j8], mpp[j8], "o", ms=6, mfc="w", mec="k", zorder=5)
            # singular relaxation cycle: left arc from u2 down to u1, jump up at u1, right arc to u2, jump down at u2
            lo = stable & (xi < 1.8) & (u >= CERT_U1) & (u <= CERT_U2)
            hi = stable & (xi > 1.8) & (u >= CERT_U1) & (u <= CERT_U2)
            ax.plot(np.where(lo, u, np.nan), np.where(lo, mpp, np.nan), "-", color="tab:blue", lw=3.2, alpha=0.45)
            ax.plot(np.where(hi, u, np.nan), np.where(hi, mpp, np.nan), "-", color="tab:blue", lw=3.2, alpha=0.45)
            for uf, xif in ((CERT_U1, CERT_XI1), (CERT_U2, CERT_XI2)):
                jf = int(np.argmin(np.abs(xi - xif)))
                other = np.where((stable) & (np.abs(u - uf) < 0.02) & (np.abs(xi - xif) > 0.6))[0]
                jo = other[np.argmin(np.abs(u[other] - uf))]
                ax.annotate("", xy=(uf, mpp[jo]), xytext=(uf, mpp[jf]),
                            arrowprops=dict(arrowstyle="-|>", color="tab:blue", lw=1.6, ls=":"))
        ax.set_yscale("log")
        ax.set_xlim(0, 12.5)
        ax.set_ylim(5e-3, 20)
        ax.set_xlabel(r"bound decoy $u=[XZ]$")
        ax.set_title(title, fontsize=10)
    axs[0].set_ylabel(r"$[\mathrm{M_{pp}}]$ on the critical set")
    # (c) MppF
    uF = np.array([s["u"] for s in curveF])
    mF = np.array([s["Mpp"] for s in curveF])
    wF = np.array([w_of(s, "MppF") for s in curveF])
    ax = axs[2]
    ax.plot(uF, mF, "-", color="0.25", lw=1.6)
    for idx in range(15, len(curveF) - 15, 40):
        if abs(wF[idx]) < 1e-3:
            continue
        j = idx + int(6 * np.sign(wF[idx]))
        ax.annotate("", xy=(uF[j], mF[j]), xytext=(uF[idx], mF[idx]),
                    arrowprops=dict(arrowstyle="-|>", mutation_scale=14, color="tab:green", lw=1.6))
    j = int(np.argmin(np.abs(uF - CERT_UF)))
    ax.plot(uF[j], mF[j], "o", ms=6, color="k", zorder=5)
    NUMBERS["mppf_equilibrium_numeric"] = float(uF[np.argmin(np.abs(wF))])
    ax.set_xlim(0, 5.6)
    ax.set_xlabel(r"bound decoy $u=[XZ]$")
    ax.set_title(r"(c) decoy on $\mathrm{M_{pp}F}$", fontsize=10)
    for a in axs:
        a.grid(alpha=0.25, lw=0.5)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(FIG, "fig_mechanism." + ext), dpi=200)
    plt.close(fig)


# ---------------------------------------------------------------- full system with a decoy on MpE
SPEC = ["M", "Mp", "Mpp", "E", "F", "ME", "MpE", "MppF", "MpF", "Z", "XZ"]


def rhs_full(t, y, eps, target="MpE"):
    M, Mp, Mpp, E, F, ME, MpE, MppF, MpF, Z, XZ = y
    v1, v2 = A1 * M * E, K1 * ME
    v3, v4 = A2 * Mp * E, K2 * MpE
    v5, v6 = A3 * Mpp * F, L2 * MppF
    v7, v8 = A4 * Mp * F, L1 * MpF
    X = {"MpE": MpE, "ME": ME}[target]
    vb = eps * (KON0 * X * Z - KOFF0 * XZ)
    d = np.array([-v1 + v8, v2 - v3 + v6 - v7, v4 - v5, -v1 + v2 - v3 + v4, -v5 + v6 - v7 + v8,
                  v1 - v2, v3 - v4, v5 - v6, v7 - v8, -vb, vb])
    d[SPEC.index(target)] -= vb
    return d


def jac_full(y, eps, h=1e-7):
    n = len(y)
    J = np.zeros((n, n))
    f0 = rhs_full(0, y, eps)
    for j in range(n):
        yy = y.copy()
        dy = h * max(1.0, abs(y[j]))
        yy[j] += dy
        J[:, j] = (rhs_full(0, yy, eps) - f0) / dy
    return J


def class_eigs(y, eps):
    """Eigenvalues of the full Jacobian on the 7-dimensional class (drop the four zero eigenvalues)."""
    lam = np.linalg.eigvals(jac_full(y, eps))
    lam = sorted(lam, key=lambda z: abs(z))
    return np.array(lam[4:])


def example_state():
    return np.array([1, 0.25, 1, 2, 1, 4, 2, 4, 1, 8, 8], dtype=float)


def simulate(eps, Z=ZT, T=None, y0=None, rtol=1e-10, atol=1e-12):
    y = example_state() if y0 is None else np.array(y0, float)
    if y0 is None:
        y[9] = Z - y[10]
        y[2] += 1e-3; y[1] -= 1e-3      # small perturbation off the saddle, totals unchanged
    sol = solve_ivp(rhs_full, (0, T), y, args=(eps,), method="LSODA", rtol=rtol, atol=atol, dense_output=True)
    return sol


def periods_from(sol, t0):
    t = np.linspace(t0, sol.t[-1], 400000)
    u = sol.sol(t)[10]
    m = u.mean()
    up = np.where((u[:-1] < m) & (u[1:] >= m))[0]
    tc = t[up] + (m - u[up]) / (u[up + 1] - u[up]) * (t[up + 1] - t[up])
    return np.diff(tc), t, u


def fig_timeseries():
    eps = 1 / 100
    sol = simulate(eps, T=9.0e4)
    P, t, u = periods_from(sol, 4.0e4)
    per = float(np.median(P)) if len(P) else float("nan")
    NUMBERS["period_numeric_eps_1_100"] = per
    NUMBERS["u_range_numeric_eps_1_100"] = [float(u.min()), float(u.max())]
    tt = np.linspace(sol.t[-1] - 2.2 * per, sol.t[-1], 20000)
    Y = sol.sol(tt)
    fig, axs = plt.subplots(2, 1, figsize=(7.0, 4.4), sharex=True)
    axs[0].plot(tt - tt[0], Y[2], color="tab:purple", lw=1.2)
    axs[0].set_yscale("log")
    axs[0].set_ylabel(r"$[\mathrm{M_{pp}}]$")
    axs[1].plot(tt - tt[0], Y[10], color="tab:blue", lw=1.2)
    for uf in (CERT_U1, CERT_U2):
        axs[1].axhline(uf, color="tab:red", lw=0.9, ls="--")
    axs[1].text(0.985, CERT_U1 + 0.03, r"$u_1$", color="tab:red", ha="right", va="bottom", transform=axs[1].get_yaxis_transform())
    axs[1].text(0.985, CERT_U2 - 0.03, r"$u_2$", color="tab:red", ha="right", va="top", transform=axs[1].get_yaxis_transform())
    axs[1].set_ylabel(r"$u=[\mathrm{M_pE}Z]$")
    axs[1].set_xlabel("time")
    for a in axs:
        a.grid(alpha=0.25, lw=0.5)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(FIG, "fig_timeseries." + ext), dpi=200)
    plt.close(fig)


def fig_bifurcation(curve):
    """Decoy on MpE, Kd = 2, eps = 1/100: equilibria and cycles as the decoy total Z_T varies."""
    eps, Kd = 1 / 100, 2.0
    # equilibria of the full system lie on the critical set where w = 0:  Z_T = u (1 + Kd / xi)
    Zs, Us, st = [], [], []
    for s in curve[::3]:
        Z = s["u"] * (1 + Kd / s["xi"])
        if not (0 < Z < 30) or s["u"] <= 0:
            continue
        y = np.array([s[k] for k in SPEC[:9]] + [Z - s["u"], s["u"]])
        lam = class_eigs(y, eps)
        Zs.append(Z); Us.append(s["u"]); st.append(int(np.sum(lam.real > 0)))
    Zs, Us, st = map(np.array, (Zs, Us, st))
    # singular-limit window at Kd = 2 from the certified fold data: xi1 (Z-u1)/u1 < Kd < xi2 (Z-u2)/u2
    zlo = CERT_U2 * (1 + Kd / CERT_XI2)
    zhi = CERT_U1 * (1 + Kd / CERT_XI1)
    NUMBERS["singular_window_Kd2"] = [zlo, zhi]
    # attracting cycles: integrate from the perturbed equilibrium, record the u-range after transients
    Zgrid = np.round(np.arange(13.0, 22.01, 0.5), 3)
    cyc = []
    for Z in Zgrid:
        s0 = min(curve, key=lambda s: abs(s["u"] * (1 + Kd / s["xi"]) - Z) if 6 < s["u"] < 9 else 1e9)
        y0 = np.array([s0[k] for k in SPEC[:9]] + [Z - s0["u"], s0["u"]])
        y0[2] *= 1.001
        y0[1] -= y0[2] / 1.001 * 0.001
        sol = solve_ivp(rhs_full, (0, 6.0e4), y0, args=(eps,), method="LSODA", rtol=1e-9, atol=1e-11,
                        dense_output=True)
        t = np.linspace(3.0e4, 6.0e4, 60000)
        u = sol.sol(t)[10]
        cyc.append((float(Z), float(u.min()), float(u.max())))
    NUMBERS["bifurcation_cycles"] = cyc
    fig, ax = plt.subplots(figsize=(6.6, 4.0))
    for k, (ls, lab) in enumerate((("-", "stable equilibrium"), ("--", "one unstable eigenvalue"),
                                   (":", "two unstable eigenvalues"))):
        m = st == k
        ax.plot(np.where(m, Zs, np.nan), np.where(m, Us, np.nan), ls, color="0.2", lw=1.5, label=lab)
    osc = [(Z, a, b) for Z, a, b in cyc if b - a > 0.05]
    if osc:
        Zo, a, b = map(np.array, zip(*osc))
        ax.plot(Zo, a, "o", color="tab:blue", ms=4, label="attracting cycle: min and max of $u$")
        ax.plot(Zo, b, "o", color="tab:blue", ms=4)
    ax.axvspan(zlo, zhi, color="tab:blue", alpha=0.10, lw=0, label=r"singular-limit window at $K_d=2$")
    for uf in (CERT_U1, CERT_U2):
        ax.axhline(uf, color="tab:red", lw=0.8, ls="--")
    ax.axvline(16, color="0.5", lw=0.8)
    ax.set_xlim(12.5, 22.5)
    ax.set_ylim(5.5, 10.5)
    ax.set_xlabel(r"decoy total $Z_{\mathrm{tot}}$")
    ax.set_ylabel(r"bound decoy $u$")
    ax.legend(fontsize=7, loc="upper left")
    ax.grid(alpha=0.25, lw=0.5)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(FIG, "fig_bifurcation." + ext), dpi=200)
    plt.close(fig)


def fig_design():
    fig, axs = plt.subplots(1, 2, figsize=(10.0, 3.8))
    for ax, kon, tag in ((axs[0], 1.6e5, "(a)"), (axs[1], 1.6e4, "(b)")):
        d = json.load(open(os.path.join(DATA, "locus2_Mp_MAPKK_%s.json" % ("1.6e+05" if kon == 1.6e5 else "1.6e+04"))))
        for b in d["branches"]:
            P = [p for p in b["points"] if p["omega"] > 1e-4]          # continuation order
            Kd = np.array([p["Kd"] for p in P]); DT = np.array([p["D_T"] for p in P])
            l1 = np.array([p["l1"] for p in P])
            ax.plot(np.where(l1 < 0, Kd, np.nan), np.where(l1 < 0, DT, np.nan), "-", color="tab:green", lw=1.6)
            ax.plot(np.where(l1 > 0, Kd, np.nan), np.where(l1 > 0, DT, np.nan), "--", color="tab:red", lw=1.4)
        kd = CERT_KD[kon]
        for D in CERT_DT[kon]:
            ax.plot(kd, D, "s", ms=6, color="k", zorder=6)
        ax.axvline(kd, color="0.6", lw=0.8)
        ax.axvspan(0.04, 1.367, color="0.9", lw=0, zorder=0)
        ax.set_xscale("log")
        ax.set_xlim(0.5, 120 if kon == 1.6e4 else 9)
        ax.set_yscale("log")
        ax.set_ylim(4000, 8e4 if kon == 1.6e4 else 1.2e4)
        ax.set_xlabel(r"binder dissociation constant $K_d$ (nM)")
        ax.set_ylabel(r"binder total $D_T$ at the Hopf point (nM)")
        ax.set_title(r"%s $k_{\mathrm{on}}=%s\cdot10^{%d}\ \mathrm{M^{-1}s^{-1}}$" % (tag, "1.6", int(np.log10(kon / 1.6))),
                     fontsize=10)
        ax.grid(alpha=0.25, lw=0.5, which="both")
        from matplotlib.ticker import FuncFormatter, NullFormatter
        fmt = FuncFormatter(lambda v, _: ("%g" % v))
        for axis in (ax.xaxis, ax.yaxis):
            axis.set_major_formatter(fmt)
            axis.set_minor_formatter(NullFormatter())
        ax.set_yticks([5000, 7000, 10000] if kon == 1.6e5 else [5000, 10000, 20000, 50000])
        ax.set_xticks([0.5, 1, 2, 5] if kon == 1.6e5 else [1, 2, 5, 10, 20, 50, 100])
    axs[0].plot([], [], "-", color="tab:green", label="Hopf, first Lyapunov coefficient $<0$")
    axs[0].plot([], [], "--", color="tab:red", label="Hopf, first Lyapunov coefficient $>0$")
    axs[0].plot([], [], "s", color="k", label="certified Hopf points")
    axs[0].legend(fontsize=7, loc="upper left")
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(FIG, "fig_design." + ext), dpi=200)
    plt.close(fig)


def main():
    plt.rcParams.update({"font.size": 9})
    curve = kinase_layer_curve()
    curveF = mppf_layer_curve()
    fig_mechanism(curve, curveF)
    fig_design()
    fig_timeseries()
    fig_bifurcation(curve)
    json.dump(NUMBERS, open(os.path.join(FIG, "fig_numbers.json"), "w"), indent=1)
    print(json.dumps(NUMBERS, indent=1))


if __name__ == "__main__":
    main()
