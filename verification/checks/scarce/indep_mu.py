# Independent float/mp check of the certificate's lifted compound measure, built from the 9-species mass-action DFC
# (own derivation, sympy), own compound, own lift, own H.  Usage: python3 -I indep_mu.py <json> <order> [eps_factor]
import sys, json, itertools
import sympy as sp, mpmath as mp
mp.mp.dps = 40
Fr = sp.Rational
a1, a2, a3, a4 = Fr(2), Fr(1), Fr(1, 2), Fr(16); k1, k2, l2, l1 = Fr(1), Fr(1, 4), Fr(1, 8), Fr(4)
b = [0, 0, 0, 0]
js = json.load(open(sys.argv[1])); order = int(sys.argv[2]); fac = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
name = sys.argv[1].split('/')[-1].split('_')[0]
if name == 'paper':
    S, c = Fr(85, 4), Fr(3, 8)
else:
    uA = Fr(8685742456, 10**9); S, c = Fr(85, 4) - uA, Fr(6) / (16 - uA)
eps_s = sp.Symbol('eps')
X0, X2 = sp.symbols('X0 X2'); w = sp.symbols('w1:5')
X1 = 1 - X0 - X2
A1, A2, A3, A4 = a1 * S, a2 * S, a3 * S, a4 * S
kap1, kap2, lam2, lam1 = b[0] + k1, b[1] + k2, b[2] + l2, b[3] + l1
def hmap(X0, X2):
    X1 = 1 - X0 - X2
    u, v = A1 * X0 / kap1, A2 * X1 / kap2; up_, vp = A3 * X2 / lam2, A4 * X1 / lam1
    return [u / (1 + u + v), v / (1 + u + v), up_ / (1 + up_ + vp), vp / (1 + up_ + vp)]
h = sp.Matrix(hmap(X0, X2))
Dh = h.jacobian([X0, X2])
# 9-species mass action
ET = eps_s * S; FT = c * ET
def field_xyz(X0, X2, y):
    ME, MpE, MppF, MpF = ET * y[0], ET * y[1], FT * y[2], FT * y[3]
    M = S * X0 - ME; Mpp = S * X2 - MppF; Mp = S * (1 - X0 - X2) - MpE - MpF
    E = ET - ME - MpE; F = FT - MppF - MpF
    r = dict(b1=a1 * M * E, u1=b[0] * ME, c1=k1 * ME, b2=a2 * Mp * E, u2=b[1] * MpE, c2=k2 * MpE,
             b3=a3 * Mpp * F, u3=b[2] * MppF, c3=l2 * MppF, b4=a4 * Mp * F, u4=b[3] * MpF, c4=l1 * MpF)
    dM = -r['b1'] + r['u1'] + r['c4']
    dME = r['b1'] - r['u1'] - r['c1']
    dMpE = r['b2'] - r['u2'] - r['c2']
    dMpp = -r['b3'] + r['u3'] + r['c2']
    dMppF = r['b3'] - r['u3'] - r['c3']
    dMpF = r['b4'] - r['u4'] - r['c4']
    Xd = sp.Matrix([(dM + dME) / S, (dMpp + dMppF) / S])
    yd = sp.Matrix([dME / ET, dMpE / ET, dMppF / FT, dMpF / FT])
    return Xd, yd
if order == 1:
    y = [h[i] + w[i] for i in range(4)]
    Xd, yd = field_xyz(X0, X2, y)
    wd = yd - Dh * Xd
else:
    # h1 = -A^{-1} rho(X, h), rho = g1(h) - Dh C h ; own construction via eps-expansion of the exact fast field:
    # fast field y' = A(X)(y-h) + eps*g1(y) => g1(h) = d/deps [y' at y=h] ; C h = d/deps [X' at y=h]
    Xd_h, yd_h = field_xyz(X0, X2, list(h))
    g1h = sp.Matrix([sp.simplify(sp.diff(e, eps_s)) for e in yd_h])
    Ch = sp.Matrix([sp.simplify(e / eps_s) for e in Xd_h])
    rho = g1h - Dh * Ch
    # A(X): Jacobian of y' wrt y at eps = 0
    yv = sp.symbols('y1:5')
    _, ydy = field_xyz(X0, X2, list(yv))
    A = ydy.jacobian(yv).applyfunc(sp.cancel).subs(eps_s, 0)
    h1 = -A.inv() * rho
    h1 = sp.Matrix([sp.simplify(e) for e in h1])
    Dh1 = h1.jacobian([X0, X2])
    y = [h[i] + eps_s * h1[i] + w[i] for i in range(4)]
    Xd, yd = field_xyz(X0, X2, y)
    wd = yd - Dh * Xd - eps_s * Dh1 * Xd
fld = sp.Matrix(list(Xd) + list(wd))
vars6 = [X0, X2] + list(w)
J = fld.jacobian(vars6)
Jf = sp.lambdify([eps_s] + vars6, J, 'mpmath')
# structured part: blockdiag(0, A(X)) with A = fast-fast block at eps = 0
yv = sp.symbols('y1:5')
_, ydy = field_xyz(X0, X2, list(yv))
Aeps0 = ydy.jacobian(yv).applyfunc(sp.cancel).subs(eps_s, 0)
Af = sp.lambdify([X0, X2], Aeps0, 'mpmath')
PAIRS = list(itertools.combinations(range(6), 2))
def comp2(J):
    n = 15; C = mp.zeros(n, n)
    for p, (i, j) in enumerate(PAIRS):
        for q, (k, l) in enumerate(PAIRS):
            # (J e_k) ^ e_l + e_k ^ (J e_l), coefficient on e_i ^ e_j
            val = 0
            if l == j: val += J[i, k]
            if l == i: val -= J[j, k]
            if k == i: val += J[j, l]
            if k == j: val -= J[i, l]
            C[p, q] = val
    return C
IDX = {p: i for i, p in enumerate(PAIRS)}
Lz = [[1, 0], [0, 1], [-1, -1]]; Lp = [[1, 0, 0], [0, 1, 0]]
Mm = mp.zeros(24, 15); Mpl = mp.zeros(15, 24)
Mm[0, IDX[(0, 1)]] = 1; Mpl[IDX[(0, 1)], 0] = 1
for s, base in ((0, 1), (1, 7)):
    for blk, fast in ((0, (2, 3)), (1, (4, 5))):
        for a_ in range(3):
            for b_ in range(2):
                Mm[base + 3 * blk + a_, IDX[(s, fast[b_])]] = Lz[a_][b_]
                Mpl[IDX[(s, fast[b_])], base + 3 * blk + a_] = Lp[b_][a_]
Mm[13, IDX[(2, 3)]] = 1; Mpl[IDX[(2, 3)], 13] = 1; Mm[14, IDX[(4, 5)]] = 1; Mpl[IDX[(4, 5)], 14] = 1
for a_ in range(3):
    for b_ in range(3):
        r = 15 + 3 * a_ + b_
        for i in range(2):
            for j in range(2):
                Mm[r, IDX[((2, 3)[i], (4, 5)[j])]] += Lz[a_][i] * Lz[b_][j]
                Mpl[IDX[((2, 3)[i], (4, 5)[j])], r] += Lp[i][a_] * Lp[j][b_]
assert mp.norm(Mpl * Mm - mp.eye(15)) == 0
def Hmine(x0, x2):
    x1 = 1 - x0 - x2
    al, ga, al2, ga2 = A1 * x0, A2 * x1, A3 * x2, A4 * x1
    kE, kF = min(kap1, kap2), min(lam1, lam2)
    HE = mp.matrix([[-kap1, 0, al], [0, -kap2, ga], [kap1 - kE, kap2 - kE, -al - ga - kE]])
    HF = mp.matrix([[-lam2, 0, al2], [0, -lam1, ga2], [lam2 - kF, lam1 - kF, -al2 - ga2 - kF]])
    H = mp.zeros(24, 24)
    for base in (1, 7):
        for i in range(3):
            for j in range(3):
                H[base + i, base + j] = HE[i, j]; H[base + 3 + i, base + 3 + j] = HF[i, j]
    H[13, 13] = -(al + kap1 + ga + kap2); H[14, 14] = -(al2 + lam2 + ga2 + lam1)
    for a_ in range(3):
        for b_ in range(3):
            for a2_ in range(3):
                for b2_ in range(3):
                    H[15 + 3 * a_ + b_, 15 + 3 * a2_ + b2_] = HE[a_, a2_] * (b_ == b2_) + (a_ == a2_) * HF[b_, b2_]
    return H
W = [mp.mpf(x) for x in js['W']]
rh = js['rhat'] if order == 1 else js['rhat2']
eps = mp.mpf(js['eps_star']) * fac
HEX = [(0.5, 0), (0, 0.5), (0.5, -0.5), (-0.5, 0), (0, -0.5), (-0.5, 0.5)]
def muW(G):
    best = -mp.inf; arg = None
    for cc in range(24):
        s = G[cc, cc] + sum(W[r] / W[cc] * abs(G[r, cc]) for r in range(24) if r != cc)
        if s > best: best, arg = s, cc
    return best, arg
import random
random.seed(5)
pts = [(0, 0), (1e-3, 1e-3), (0.02, 0.02), (0.1, 0.05), (1/3, 1/3), (0.5, 0.0), (0.0, 0.5), (0.98, 0.01), (0.01, 0.98), (0.3, 0.69)]
pts += [(random.random() * 0.2, random.random() * 0.2) for _ in range(6)]
worst = -mp.inf; ident = 0; warg = None
for (x0, x2) in pts:
    x0 = mp.mpf(x0); x2 = mp.mpf(x2)
    H = Hmine(x0, x2)
    Js = mp.zeros(6, 6); Aa = Af(x0, x2)
    for i in range(4):
        for j in range(4):
            Js[2 + i, 2 + j] = Aa[i, j]
    ident = max(ident, mp.norm(H * Mm - Mm * comp2(Js), 1))
    Cs = comp2(Js)
    for e in HEX:
        for f in HEX:
            v = [e[0] * rh[0], e[1] * rh[0], f[0] * rh[1], f[1] * rh[1]]
            wv = [eps * vi for vi in v] if order == 1 else [eps * eps * vi for vi in v]
            Jm = Jf(eps, x0, x2, *wv)
            G = H + Mm * (comp2(Jm) - Cs) * Mpl
            m, arg = muW(G)
            assert mp.isfinite(m), 'nan in G'
            if m > worst:
                worst, warg = m, (float(x0), float(x2), e, f, arg)
print(sys.argv[1], 'order', order, 'eps', mp.nstr(eps, 6), 'max mu_W(G) over samples =', mp.nstr(worst, 8), 'at', warg,
      '; ||HM - M J_s^[2]|| =', mp.nstr(ident, 3))
