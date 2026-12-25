"""Regenerate the paper's figures (paper/figs/fig1..fig6, census_switches.csv).

Run from anywhere:  python3 paper/figs/make_figs.py [outdir]
Inputs (read only):
  results/decoy-criterion/double_zero_example.json       explicit double-zero point of NINE + decoy on MpE
  checks/index-theorem/census_recheck.json                exact census recheck (firing pairs, kappa limits)
Everything else is recomputed here: the NINE Jacobian and characteristic polynomials (exact, sympy),
the quadrant criterion, the imaginary-pair curve, eigenvalue counts, a pseudo-arclength continuation of the
core steady states, and ODE simulations of the extended (decoy) system.
Each figure function returns a matplotlib Figure; main() saves PDF + PNG.
"""
import csv, json, os, sys
from fractions import Fraction as Fr
import numpy as np
import sympy as sp
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
EXAMPLE = os.path.join(ROOT, "results", "decoy-criterion", "double_zero_example.json")
CENSUS = os.path.join(ROOT, "checks", "index-theorem", "census_recheck.json")

# ----------------------------------------------------------------------------- style (plain matplotlib)
BLUE, ORANGE, GREY, DARK = "#0072B2", "#D55E00", "#6B6B6B", "#222222"
PALE = ["#FFFFFF", "#D9D9D9", "#C6DBEF", "#F2E6C9"]  # stable / saddle / unstable focus / unstable node


def style():
    matplotlib.rcParams.update({
        "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8,
        "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False,
        "xtick.direction": "out", "ytick.direction": "out", "legend.frameon": False,
        "axes.titlelocation": "left", "axes.titleweight": "regular", "savefig.dpi": 400,
        "savefig.bbox": "tight", "pdf.fonttype": 42, "ps.fonttype": 42, "lines.linewidth": 1.4,
    })


def letter(ax, s):
    ax.text(-0.16, 1.03, s, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="left")


# ----------------------------------------------------------------------------- the networks
CORE = ["M", "Mp", "Mpp", "E", "F", "ME", "MpE", "MppF", "MpF"]
RX = [("M+E", "ME"), ("ME", "Mp+E"), ("Mp+E", "MpE"), ("MpE", "Mpp+E"),
      ("Mpp+F", "MppF"), ("MppF", "Mp+F"), ("Mp+F", "MpF"), ("MpF", "M+F")]
EXT = CORE + ["Z", "MpEZ"]
RXE = RX + [("MpE+Z", "MpEZ"), ("MpEZ", "MpE+Z")]
lam = sp.symbols("lam")


def parse(s):
    return [t.strip() for t in s.split("+")]


def load_example():
    d = json.load(open(EXAMPLE))
    x = [Fr(v) for v in d["x"]][:9]
    k = [Fr(v) for v in d["k"]][:8]
    return x, k


def jac_exact(species, reactions, k, x):
    ix = {s: i for i, s in enumerate(species)}
    J = sp.zeros(len(species), len(species))
    for (a, b), kr in zip(reactions, k):
        A, B = parse(a), parse(b)
        for q in A:
            d = sp.Rational(kr.numerator, kr.denominator)
            for o in A:
                if o != q:
                    d *= sp.Rational(x[ix[o]].numerator, x[ix[o]].denominator)
            for t in A:
                J[ix[t], ix[q]] -= d
            for t in B:
                J[ix[t], ix[q]] += d
    return J


class Core:
    """NINE at the explicit example state: reduced polynomials p and r_X (conservation zeros stripped)."""

    def __init__(self):
        self.x, self.k = load_example()
        J = jac_exact(CORE, RX, self.k, self.x)
        p = sp.Poly((lam * sp.eye(9) - J).det(method="berkowitz"), lam).all_coeffs()
        assert p[-3:] == [0, 0, 0]  # three conservation laws
        self.p = np.array([float(c) for c in p[:-3]])
        self.p_exact = p[:-3]
        self.r, self.r_exact = {}, {}
        for X in CORE:
            i = CORE.index(X)
            Jm = J.copy(); Jm.row_del(i); Jm.col_del(i)
            r = sp.Poly((lam * sp.eye(8) - Jm).det(method="berkowitz"), lam).all_coeffs()
            assert r[-2:] == [0, 0]  # every species of NINE lies in some conservation law
            self.r[X] = np.array([float(c) for c in r[:-2]])
            self.r_exact[X] = r[:-2]

    def phi(self, X, w):
        return np.polyval(self.p, 1j * w) / np.polyval(self.r[X], 1j * w)

    def hopf_ab(self, X, w):
        P = self.phi(X, np.atleast_1d(w))
        b = w * (-P.real) / P.imag
        a = P.imag * (b * b + w * w) / w
        return a, b

    def chi(self, a, b, X):  # reduced characteristic polynomial of the extended system
        return np.polyadd(np.polymul([1.0, b], self.p), a * self.r[X])

    def counts(self, a, b, X):
        rt = np.roots(self.chi(a, b, X))
        u = rt[rt.real > 1e-12]
        return len(u), int((np.abs(u.imag) > 1e-9).sum())

    def region(self, a, b, X):
        """0 stable, 1 saddle (one real unstable), 2 unstable focus (complex pair), 3 two real unstable."""
        n, c = self.counts(a, b, X)
        return 0 if n == 0 else 1 if n == 1 else 2 if c == 2 else 3


# ----------------------------------------------------------------------------- extended ODE
def ode_parts(species, reactions):
    ix = {s: i for i, s in enumerate(species)}
    S = np.zeros((len(species), len(reactions))); reac = []
    for j, (a, b) in enumerate(reactions):
        A, B = [ix[t] for t in parse(a)], [ix[t] for t in parse(b)]
        reac.append(A)
        for i in A: S[i, j] -= 1
        for i in B: S[i, j] += 1
    return ix, S, reac


IXE, SE, REACE = ode_parts(EXT, RXE)


def rhs(t, y, kk):
    return SE @ (kk * np.array([np.prod(y[A]) for A in REACE]))


def jac_num(t, y, kk):
    Jm = np.zeros((len(y), len(y)))
    for j, A in enumerate(REACE):
        for q in A:
            Jm[:, q] += SE[:, j] * kk[j] * np.prod([y[o] for o in A if o != q])
    return Jm


class Witness:
    """Decoy on MpE at the Hopf point of frequency w = 1/100 on the imaginary-pair curve.
    kon = beta/(2 x_MpE), koff = beta/2 are fixed; the decoy amount alpha = kon*z is varied through z only,
    so the core steady state is unchanged."""

    def __init__(self, core, w=0.01):
        self.core, self.w = core, w
        a, b = core.hopf_ab("MpE", w)
        self.aH, self.bH = float(a[0]), float(b[0])
        self.xc = np.array([float(v) for v in core.x]); self.kc = np.array([float(v) for v in core.k])
        self.xM = self.xc[CORE.index("MpE")]
        self.kon, self.koff = self.bH / (2 * self.xM), self.bH / 2

    def params(self, fac):
        z = fac * self.aH / self.kon; c = self.kon * self.xM * z / self.koff
        return np.concatenate([self.kc, [self.kon, self.koff]]), np.concatenate([self.xc, [z, c]])

    def simulate(self, fac, periods=300, keep=6, npts=6000):
        kk, xs = self.params(fac)
        y0 = xs.copy(); d = 0.01 * xs[IXE["MpE"]]  # move 1% of MpE to Mpp + E: all totals unchanged
        y0[IXE["MpE"]] -= d; y0[IXE["Mpp"]] += d; y0[IXE["E"]] += d
        T = periods * 2 * np.pi / self.w
        s = solve_ivp(rhs, (0, T), y0, args=(kk,), method="LSODA", jac=jac_num,
                      rtol=1e-10, atol=1e-13, dense_output=True)
        tt = np.linspace(T - keep * 2 * np.pi / self.w, T, npts)
        return tt, s.sol(tt), xs


# ----------------------------------------------------------------------------- core steady-state curve
def core_curve(core, Et=8.0, Ft=6.0):
    """Steady states of NINE (rates of the example) with E_tot, F_tot fixed, as M_tot varies.
    Steady states are parametrised by free (M, E, F); returns list of branches (M_tot, Mpp, n_unstable)."""
    k1, k2, k3, k4, k5, k6, k7, k8 = [float(v) for v in core.k]

    def state(M, E, F):
        v1 = k1 * M * E; Mp = v1 / (k7 * F); v3 = k3 * Mp * E
        return np.array([M, Mp, v3 / (k5 * F), E, F, v1 / k2, v3 / k4, v3 / k6, v1 / k8])

    def G(u):
        s = state(*np.exp(u))
        return np.array([np.log((s[3] + s[5] + s[6]) / Et), np.log((s[4] + s[7] + s[8]) / Ft)])

    def DG(u, h=1e-7):
        g0 = G(u)
        return np.array([(G(u + h * e) - g0) / h for e in np.eye(3)]).T

    def tangent(u, prev):
        t = np.linalg.svd(DG(u))[2][-1]
        return -t if prev is not None and t @ prev < 0 else t

    def branch(u0, sgn, ds=0.02, n=4000):
        u, t = u0.copy(), sgn * tangent(u0, None); out = [u.copy()]
        for _ in range(n):
            up = u + ds * t
            for _ in range(30):
                du = np.linalg.solve(np.vstack([DG(up), t]), -np.concatenate([G(up), [(up - u) @ t - ds]]))
                up = up + du
                if np.abs(du).max() < 1e-11: break
            t = tangent(up, t); u = up; out.append(u.copy())
            if not (-9 < u[0] < 6 and -9 < u[2] < 6): break
        return np.array(out)

    ixc = {q: i for i, q in enumerate(CORE)}
    kf = [float(v) for v in core.k]

    def jnum(x):
        Jm = np.zeros((9, 9))
        for j, (a_, b_) in enumerate(RX):
            A, B = [ixc[t] for t in parse(a_)], [ixc[t] for t in parse(b_)]
            for q in A:
                d = kf[j] * np.prod([x[o] for o in A if o != q])
                for t in A: Jm[t, q] -= d
                for t in B: Jm[t, q] += d
        return Jm

    def nunst(s):
        ev = np.linalg.eigvals(jnum(s)); ev = ev[np.abs(ev) > 1e-9 * max(1.0, np.abs(ev).max())]
        return int((ev.real > 0).sum())

    def tab(U):
        rows = []
        for u in U:
            s = state(*np.exp(u))
            rows.append((s[[0, 1, 2, 5, 6, 7, 8]].sum(), s[2], nunst(s)))
        return np.array(rows)

    u0 = np.log([1.0, 2.0, 1.0])  # the example state (a saddle)
    main = np.vstack([branch(u0, -1)[::-1], branch(u0, 1)[1:]])
    # low-phosphorylation branch: single-valued in free M, followed from small M
    low, g = [], np.log([Et, Ft])
    for M in np.logspace(-3, 3, 900):
        for _ in range(60):
            u = np.concatenate([[np.log(M)], g]); r = G(u)
            if np.abs(r).max() < 1e-12: break
            g = g - np.linalg.solve(DG(u)[:, 1:], r)
        low.append(np.concatenate([[np.log(M)], g]))
    low = np.array(low)
    return tab(main[::2]), tab(low), state


# ----------------------------------------------------------------------------- figures
def fig1():
    fig, ax = plt.subplots(figsize=(7.2, 2.7))
    ax.set_xlim(0, 10); ax.set_ylim(0, 4); ax.axis("off")
    pos = {"M": (1.2, 2.0), "Mp": (4.2, 2.0), "Mpp": (7.2, 2.0),
           "ME": (2.7, 3.35), "MpE": (5.7, 3.35), "MpF": (2.7, 0.65), "MppF": (5.7, 0.65)}
    lab = {"M": "M", "Mp": r"M$_\mathrm{p}$", "Mpp": r"M$_\mathrm{pp}$", "ME": "ME",
           "MpE": r"M$_\mathrm{p}$E", "MpF": r"M$_\mathrm{p}$F", "MppF": r"M$_\mathrm{pp}$F"}
    kind = {"MpE": "tip", "MpF": "tip", "ME": "never", "MppF": "never"}
    for s, (x, y) in pos.items():
        kd = kind.get(s)
        ec = BLUE if kd == "tip" else ORANGE if kd == "never" else DARK
        ls = "-" if kd != "never" else (0, (3, 2))
        lw = 2.0 if kd else 1.0
        ax.add_patch(FancyBboxPatch((x - 0.48, y - 0.26), 0.96, 0.52, boxstyle="round,pad=0.02",
                                    fc="white", ec=ec, lw=lw, ls=ls))
        ax.text(x, y, lab[s], ha="center", va="center", fontsize=9)

    def arr(a, b, txt=None, rad=0.0, off=(0, 0)):
        (x1, y1), (x2, y2) = a, b
        ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>", mutation_scale=8, lw=0.9,
                                     color=DARK, connectionstyle="arc3,rad=%g" % rad, shrinkA=14, shrinkB=14))
        if txt:
            ax.text((x1 + x2) / 2 + off[0], (y1 + y2) / 2 + off[1], txt, fontsize=7, color=GREY,
                    ha="center", va="center")
    arr(pos["M"], pos["ME"], "+E", off=(-0.35, 0.05)); arr(pos["ME"], pos["Mp"], "−E", off=(0.35, 0.05))
    arr(pos["Mp"], pos["MpE"], "+E", off=(-0.35, 0.05)); arr(pos["MpE"], pos["Mpp"], "−E", off=(0.35, 0.05))
    arr(pos["Mpp"], pos["MppF"], "+F", off=(0.35, -0.05)); arr(pos["MppF"], pos["Mp"], "−F", off=(-0.35, -0.05))
    arr(pos["Mp"], pos["MpF"], "+F", off=(0.35, -0.05)); arr(pos["MpF"], pos["M"], "−F", off=(-0.35, -0.05))
    # decoy
    zx, zy = 8.9, 3.35
    ax.add_patch(FancyBboxPatch((zx - 0.4, zy - 0.26), 0.8, 0.52, boxstyle="round,pad=0.02", fc="#EEF5FB",
                                ec=BLUE, lw=1.0))
    ax.text(zx, zy, "Z", ha="center", va="center", fontsize=9)
    ax.annotate("", xy=(pos["MpE"][0] + 0.52, zy), xytext=(zx - 0.44, zy),
                arrowprops=dict(arrowstyle="<|-|>", color=BLUE, lw=1.0, mutation_scale=8))
    ax.text((pos["MpE"][0] + zx) / 2 + 0.25, zy + 0.38, r"X + Z $\rightleftharpoons$ XZ (slow, inert)",
            fontsize=7, ha="center", color=BLUE)
    ax.text(zx, zy - 0.62, "decoy on X = M$_\\mathrm{p}$E\n(shown)", fontsize=7, ha="center", va="top", color=GREY)
    # key
    kx, ky = 8.05, 1.6
    ax.plot([kx, kx + 0.4], [ky, ky], color=BLUE, lw=2.0)
    ax.text(kx + 0.5, ky, "decoy on X tips\nevery saddle", fontsize=7, va="center")
    ax.plot([kx, kx + 0.4], [ky - 0.75, ky - 0.75], color=ORANGE, lw=2.0, ls=(0, (3, 2)))
    ax.text(kx + 0.5, ky - 0.75, "decoy on X never\ntips a saddle", fontsize=7, va="center")
    return fig


def fig2(core):
    fig, ax = plt.subplots(figsize=(3.5, 2.9))
    ax.fill_between([-2.6, 0], 0, 2.8, color="#EEF5FB", zorder=0, lw=0)
    w = np.logspace(-4, 3, 6000)
    for X, col, ls, name in [("MpE", BLUE, "-", r"X = M$_\mathrm{p}$E"), ("ME", ORANGE, (0, (3, 2)), "X = ME")]:
        P = core.phi(X, w)
        ax.plot(P.real, P.imag, color=col, ls=ls, lw=1.5, label=name)
        p0r0 = float(core.p_exact[-1] / core.r_exact[X][-1])
        ax.plot([p0r0], [0], "o", ms=4, color=col, mec=col, mfc="white", zorder=5)
        for wd in [1e-2, 1e-1, 1e0]:
            Pd = core.phi(X, np.array([wd]))[0]
            ax.plot([Pd.real], [Pd.imag], "o", ms=2.8, color=col, zorder=5)
    ax.plot([1], [0], "s", ms=3.5, color=DARK, zorder=6)
    ax.axhline(0, color=GREY, lw=0.6, zorder=1); ax.axvline(0, color=GREY, lw=0.6, zorder=1)
    ax.set_xlim(-2.6, 2.4); ax.set_ylim(-0.75, 2.8)
    ax.set_xlabel(r"Re $\Phi(i\omega)$"); ax.set_ylabel(r"Im $\Phi(i\omega)$")
    ax.text(-0.7, 0.9, "second quadrant:\na decoy gives\n$\\pm i\\omega$ here", fontsize=7, va="center", ha="center", color=BLUE)
    ax.annotate(r"$\omega\to0$", xy=(-2.0, 0), xytext=(-1.6, -0.5), fontsize=7,
                arrowprops=dict(arrowstyle="-", lw=0.6, color=GREY))
    ax.annotate(r"$\omega\to\infty$", xy=(1, 0), xytext=(1.25, 0.45), fontsize=7,
                arrowprops=dict(arrowstyle="-", lw=0.6, color=GREY))
    ax.legend(loc="upper left", handlelength=2.2)
    ax.set_title("Decoy on M$_\\mathrm{p}$E enters the quadrant; decoy on ME does not")
    return fig


def _regions(ax, core, A, B):
    G = np.array([[core.region(a, b, "MpE") for a in A] for b in B])
    cmap = matplotlib.colors.ListedColormap(PALE)
    ax.pcolormesh(A, B, G, cmap=cmap, vmin=-0.5, vmax=3.5, shading="nearest", rasterized=True)
    return G


def _bt(core):
    p, r = core.p_exact, core.r_exact["MpE"]
    W = p[-2] * r[-1] - p[-1] * r[-2]
    return float(p[-1] ** 2 / W), float(-p[-1] * r[-1] / W)


def fig3(core, wit):
    fig, ax = plt.subplots(figsize=(3.5, 3.0))
    A = np.logspace(-3, 0, 241); B = np.logspace(-4, 0, 241)
    _regions(ax, core, A, B)
    r = -float(core.p_exact[-1] / core.r_exact["MpE"][-1])
    ax.plot(A, A / r, color=DARK, lw=1.2, ls=(0, (4, 2)))
    w = np.logspace(-4, np.log10(0.0508), 600)
    a, b = core.hopf_ab("MpE", w)
    ax.plot(a, b, color=BLUE, lw=1.6)
    a0, b0 = _bt(core)
    ax.plot([a0], [b0], "o", ms=5, color=DARK, zorder=6)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel(r"decoy strength $\alpha$"); ax.set_ylabel(r"exchange rate $\beta$")
    ax.text(1.3e-3, 0.2, "saddle", fontsize=8)
    ax.text(0.2, 2e-3, "stable", fontsize=8)
    ax.text(0.035, 2.2e-3, "unstable\nfocus", fontsize=8, color=BLUE, ha="center")
    ax.text(2.5e-3, 1.8e-4, "unstable node", fontsize=8)
    ax.annotate("zero eigenvalue", xy=(0.012, 0.006), xytext=(0.012, 0.05), fontsize=7, ha="center",
                arrowprops=dict(arrowstyle="-", lw=0.6, color=GREY))
    ax.annotate("imaginary pair", xy=(0.11, 0.012), xytext=(0.17, 0.05), fontsize=7, color=BLUE,
                arrowprops=dict(arrowstyle="-", lw=0.6, color=BLUE))
    ax.annotate("double zero", xy=(a0, b0), xytext=(0.13, 0.25), fontsize=7, ha="center",
                arrowprops=dict(arrowstyle="-", lw=0.6, color=GREY))
    ax.set_title("Decoy on M$_\\mathrm{p}$E at the example saddle")
    ax.set_xlim(1e-3, 1); ax.set_ylim(1e-4, 1)
    return fig, (a0, b0)


def fig4(core, wit, sim):
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.2, 2.8), gridspec_kw=dict(wspace=0.38))
    main, low, _ = core_curve(core)
    for br in (main, low):
        for k_ in (0, 1):
            m = br[:, 2] == k_
            seg = np.where(m, br[:, 1], np.nan)
            a1.plot(br[:, 0], seg, color=DARK if k_ == 0 else GREY, ls="-" if k_ == 0 else (0, (3, 2)),
                    lw=1.5 if k_ == 0 else 1.2)
    a1.plot([13.25], [1.0], "o", ms=4.5, mfc="white", mec=BLUE, mew=1.2, zorder=6)
    a1.set_xscale("log"); a1.set_yscale("log")
    a1.set_xlabel(r"total substrate $M_\mathrm{tot}$"); a1.set_ylabel(r"free M$_\mathrm{pp}$")
    a1.set_xlim(3, 150); a1.set_ylim(5e-4, 400)
    a1.text(0.03, 0.9, "solid: stable\ndashed: saddle", transform=a1.transAxes, fontsize=7, va="top")
    a1.annotate("example saddle", xy=(13.25, 1.0), xytext=(25, 0.15), fontsize=7,
                arrowprops=dict(arrowstyle="-", lw=0.6, color=GREY))
    a1.set_title("Core switch: bistable above $M_\\mathrm{tot}=11.5$")
    letter(a1, "a")
    fac = np.array(sorted(sim)); lo = np.array([sim[f][0] for f in fac]); hi = np.array([sim[f][1] for f in fac])
    cyc = hi - lo > 1e-6
    a2.plot([0.93, 1.0], [1, 1], color=GREY, ls=(0, (3, 2)), lw=1.2)
    a2.plot([1.0, 1.05], [1, 1], color=DARK, lw=1.5)
    a2.plot(fac[cyc], hi[cyc], "o-", ms=3, color=BLUE, lw=1.2)
    a2.plot(fac[cyc], lo[cyc], "o-", ms=3, color=BLUE, lw=1.2)
    a2.plot([1.0], [1.0], "D", ms=4, mfc="white", mec=BLUE, mew=1.2, zorder=6)
    a2.set_xlabel(r"decoy strength $\alpha/\alpha_\mathrm{H}$"); a2.set_ylabel(r"free M$_\mathrm{pp}$")
    a2.text(1.005, 1.05, "Hopf", fontsize=7, color=BLUE)
    a2.text(0.945, 1.33, "stable cycle\n(max, min)", fontsize=7, color=BLUE, va="bottom")
    a2.text(0.965, 1.02, "unstable steady state", fontsize=7, color=GREY, ha="center", va="bottom")
    a2.text(1.03, 1.02, "stable", fontsize=7, color=DARK, ha="right", va="bottom")
    a2.set_xlim(0.93, 1.03); a2.set_ylim(0.8, 1.42)
    a2.set_title("With a slow decoy on M$_\\mathrm{p}$E: Hopf point")
    letter(a2, "b")
    return fig


def fig5(core, wit, bt):
    fig, ax = plt.subplots(figsize=(3.5, 3.0))
    a0, b0 = bt
    A = np.linspace(0.045, 0.08, 241); B = np.linspace(0.017, 0.033, 241)
    _regions(ax, core, A, B)
    r = -float(core.p_exact[-1] / core.r_exact["MpE"][-1])
    ax.plot(A, A / r, color=DARK, lw=1.2, ls=(0, (4, 2)))
    w = np.logspace(-4, np.log10(0.03), 400); a, b = core.hopf_ab("MpE", w)
    ax.plot(a, b, color=BLUE, lw=1.6)
    for wd, dx, dy in [(0.01, 0.0012, 0.0), (0.02, 0.0012, 0.0)]:
        aa, bb = core.hopf_ab("MpE", np.array([wd]))
        ax.plot(aa, bb, "o", ms=3, color=BLUE)
        ax.text(aa[0] + dx, bb[0] + dy, r"$\omega=%g$" % wd, fontsize=7, color=BLUE, va="center")
    ax.plot([wit.aH], [wit.bH], "D", ms=4.5, mfc="white", mec=BLUE, mew=1.2, zorder=7)
    ax.plot([a0], [b0], "o", ms=5, color=DARK, zorder=6)
    ax.annotate("Bogdanov–Takens", xy=(a0, b0), xytext=(0.0515, 0.031), fontsize=7, ha="center",
                arrowprops=dict(arrowstyle="-", lw=0.6, color=GREY))
    ax.text(0.0465, 0.0295, "saddle", fontsize=8)
    ax.text(0.071, 0.0285, "stable", fontsize=8)
    ax.text(0.058, 0.0185, "unstable focus", fontsize=8, color=BLUE)
    ax.set_xlim(A[0], A[-1]); ax.set_ylim(B[0], B[-1])
    ax.set_xticks([0.05, 0.06, 0.07, 0.08]); ax.set_yticks([0.02, 0.025, 0.03])
    ax.set_xlabel(r"decoy strength $\alpha$"); ax.set_ylabel(r"exchange rate $\beta$")
    ax.set_title("Near the double zero")
    return fig


def fig6(wit):
    tt, Y, xs = wit.simulate(0.97, periods=300, keep=4, npts=8000)
    t = tt - tt[0]
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(3.3, 3.2), sharex=True, gridspec_kw=dict(hspace=0.12))
    a1.plot(t, Y[IXE["Mpp"]], color=BLUE, lw=1.3)
    a1.axhline(xs[IXE["Mpp"]], color=GREY, lw=0.7, ls=(0, (3, 2)))
    a1.set_ylabel(r"free M$_\mathrm{pp}$")

    bf = Y[IXE["MpEZ"]] / (Y[IXE["MpEZ"]] + Y[IXE["MpE"]])
    a2.plot(t, bf, color=DARK, lw=1.3)
    a2.set_ylabel("bound fraction\nof M$_\\mathrm{p}$E")
    a2.set_xlabel("time (dimensionless)")
    a1.set_title(r"Stable cycle at $\alpha=0.97\,\alpha_\mathrm{H}$")
    letter(a1, "a"); letter(a2, "b")
    m = Y[IXE["Mpp"]]
    up = np.where((m[1:] > xs[IXE["Mpp"]]) & (m[:-1] <= xs[IXE["Mpp"]]))[0]
    period = float(np.mean(np.diff(tt[up]))) if len(up) > 2 else float("nan")
    return fig, dict(period=period, mpp_min=float(m.min()), mpp_max=float(m.max()),
                     bound_min=float(bf.min()), bound_max=float(bf.max()))


def census_csv(path):
    d = json.load(open(CENSUS))
    rows = []
    for key, v in d["per"].items():
        model, pt = key.split("/")
        for X, q in v["per"].items():
            if not (isinstance(q, dict) and q.get("fires")):
                continue
            kap = q.get("kappa_grid_min", [None, None])[1]
            br = q.get("bound_ratio_at_witness")
            rows.append(dict(model=model, species=X,
                             min_bound_fraction=None if kap is None else round(kap / (1 + kap), 4),
                             bound_fraction_at_witness=None if br is None else round(br / (1 + br), 4),
                             transversal=q.get("re_dl") is not None and q.get("re_dl") != 0,
                             rest_stable=q.get("rest_nR") == 0))
    with open(path, "w", newline="") as f:
        wtr = csv.DictWriter(f, fieldnames=list(rows[0])); wtr.writeheader(); wtr.writerows(rows)
    return rows


def main(out=HERE):
    style()
    core = Core(); wit = Witness(core)
    sim = {}
    for fac in [0.94, 0.945, 0.95, 0.96, 0.97, 0.98, 0.99, 0.995, 0.999]:
        _, Y, _ = wit.simulate(fac)
        sim[fac] = (float(Y[IXE["Mpp"]].min()), float(Y[IXE["Mpp"]].max()))
    figs = {"fig1_schematic": fig1(), "fig2_quadrant": fig2(core)}
    f3, bt = fig3(core, wit); figs["fig3_binder_plane"] = f3
    figs["fig4_bifurcation"] = fig4(core, wit, sim)
    figs["fig5_bt_unfolding"] = fig5(core, wit, bt)
    f6, info = fig6(wit); figs["fig6_timeseries"] = f6
    for name, fig in figs.items():
        fig.savefig(os.path.join(out, name + ".pdf")); fig.savefig(os.path.join(out, name + ".png"))
    rows = census_csv(os.path.join(out, "census_switches.csv"))
    summary = dict(alpha_H=wit.aH, beta_H=wit.bH, kon=wit.kon, koff=wit.koff, bt=bt, sim=sim, cycle=info,
                   census_pairs=len(rows))
    json.dump(summary, open(os.path.join(out, "fig_numbers.json"), "w"), indent=1, default=float)
    return figs, summary


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else HERE)
