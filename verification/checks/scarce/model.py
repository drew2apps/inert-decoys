"""Explicit scarce-enzyme certificate for the dual futile cycle (DFC): model in total/tQSS coordinates.

Coordinates (all dimensionless, original time t):
  X0 = ([M]+[ME])/S_T,  X2 = ([Mpp]+[MppF])/S_T,  X1 = 1 - X0 - X2
  y = (y1, y2) = ([ME], [MpE])/E_T,   z = (z1, z2) = ([MppF], [MpF])/F_T
  eps = E_T/S_T,  c = F_T/E_T.
Exact equations (mass action, binding variants b_i >= 0, irreversible catalysis):
  X0' = eps(-k1 y1 + c l1 z2),          X2' = eps(k2 y2 - c l2 z1)
  y1' = A1 X0 eE - kE1 y1 - eps A1 y1 eE,               eE = 1 - y1 - y2
  y2' = A2 X1 eE - kE2 y2 - eps A2 (y2 + c z2) eE
  z1' = A3 X2 eF - kF1 z1 - eps A3 c z1 eF,             eF = 1 - z1 - z2
  z2' = A4 X1 eF - kF2 z2 - eps A4 (y2 + c z2) eF
with Ai = ai*S_T, kE1 = b1+k1, kE2 = b2+k2, kF1 = b3+l2 (MppF), kF2 = b4+l1 (MpF).
Decoupled coordinates: w = (y, z) - h(X), h = tQSS map (eps = 0 stationary distribution of the two enzyme chains).
Everything here is written with generic scalar arithmetic so that it runs with floats or with python-flint arb balls.
"""
import itertools

PAIRS6 = list(itertools.combinations(range(6), 2))   # basis of Lambda^2 R^6; 0,1 = X0,X2; 2..5 = w1..w4


class Rates:
    def __init__(self, a, b, k, S, c, one):
        """a = (a1,a2,a3,a4) binding constants, b = (b1,b2,b3,b4) unbinding, k = (k1,k2,l2,l1) catalytic
        (k1: ME->Mp, k2: MpE->Mpp, l2: MppF->Mp, l1: MpF->M). one = the number 1 in the arithmetic used."""
        self.one = one
        self.A1, self.A2, self.A3, self.A4 = [one * ai * S for ai in a]
        self.k1, self.k2, self.l2, self.l1 = [one * x for x in k]
        self.kE1 = one * (b[0] + k[0]); self.kE2 = one * (b[1] + k[1])
        self.kF1 = one * (b[2] + k[2]); self.kF2 = one * (b[3] + k[3])
        self.c = one * c
        self.kE = min(b[0] + k[0], b[1] + k[1]) * one
        self.kF = min(b[2] + k[2], b[3] + k[3]) * one
        # catalytic matrix C (slow' = eps * C y)
        z = 0 * one
        self.C = [[-self.k1, z, z, self.c * self.l1], [z, self.k2, -self.c * self.l2, z]]


def zeros(n, m, z):
    return [[z for _ in range(m)] for _ in range(n)]


def matmul(A, B, z):
    n, m, p = len(A), len(B), len(B[0])
    out = zeros(n, p, z)
    for i in range(n):
        Ai = A[i]
        for k in range(m):
            a = Ai[k]
            if a == 0:
                continue
            Bk = B[k]
            row = out[i]
            for j in range(p):
                row[j] = row[j] + a * Bk[j]
    return out


def qss(P, X0, X2, X1=None):
    """h, Dh (4x2), D2h (4 x 2 x 2) at slow state (X0, X2); X1 = 1 - X0 - X2 unless given (interval enclosure)."""
    one = P.one; z = 0 * one
    if X1 is None: X1 = one - X0 - X2
    out_h = []; out_D = []; out_D2 = []
    # kinase: u = A1 X0/kE1, v = A2 X1/kE2 ; du/dX = (A1/kE1, 0), dv/dX = (-A2/kE2, -A2/kE2)
    # phosphatase: u = A3 X2/kF1 (MppF), v = A4 X1/kF2 (MpF); du/dX = (0, A3/kF1), dv/dX = (-A4/kF2, -A4/kF2)
    for (u, v, du, dv) in [(P.A1 * X0 / P.kE1, P.A2 * X1 / P.kE2, (P.A1 / P.kE1, z), (-P.A2 / P.kE2, -P.A2 / P.kE2)),
                           (P.A3 * X2 / P.kF1, P.A4 * X1 / P.kF2, (z, P.A3 / P.kF1), (-P.A4 / P.kF2, -P.A4 / P.kF2))]:
        Z = one + u + v; Z2 = Z * Z; Z3 = Z2 * Z
        phi = u / Z; psi = v / Z
        phi_u = (one + v) / Z2; phi_v = -u / Z2
        psi_u = -v / Z2; psi_v = (one + u) / Z2
        phi_uu = -2 * (one + v) / Z3; phi_uv = (u - v - one) / Z3; phi_vv = 2 * u / Z3
        psi_uu = 2 * v / Z3; psi_uv = (v - u - one) / Z3; psi_vv = -2 * (one + u) / Z3
        out_h += [phi, psi]
        out_D.append([phi_u * du[j] + phi_v * dv[j] for j in range(2)])
        out_D.append([psi_u * du[j] + psi_v * dv[j] for j in range(2)])
        for (fuu, fuv, fvv) in [(phi_uu, phi_uv, phi_vv), (psi_uu, psi_uv, psi_vv)]:
            out_D2.append([[fuu * du[i] * du[j] + fuv * (du[i] * dv[j] + dv[i] * du[j]) + fvv * dv[i] * dv[j]
                            for j in range(2)] for i in range(2)])
    return out_h, out_D, out_D2


def fastA(P, X0, X2, X1=None):
    """A(X) (4x4, block diagonal) and dA/dX0, dA/dX2."""
    one = P.one; z = 0 * one
    if X1 is None: X1 = one - X0 - X2
    al, ga = P.A1 * X0, P.A2 * X1
    al2, ga2 = P.A3 * X2, P.A4 * X1
    A = [[-al - P.kE1, -al, z, z], [-ga, -ga - P.kE2, z, z],
         [z, z, -al2 - P.kF1, -al2], [z, z, -ga2, -ga2 - P.kF2]]
    dA0 = [[-P.A1, -P.A1, z, z], [P.A2, P.A2, z, z], [z, z, z, z], [z, z, P.A4, P.A4]]
    dA2 = [[z, z, z, z], [P.A2, P.A2, z, z], [z, z, -P.A3, -P.A3], [z, z, P.A4, P.A4]]
    return A, dA0, dA2


def g1(P, y):
    one = P.one
    y1, y2, z1, z2 = y
    eE = one - y1 - y2; eF = one - z1 - z2; m = y2 + P.c * z2
    return [-P.A1 * y1 * eE, -P.A2 * m * eE, -P.A3 * P.c * z1 * eF, -P.A4 * m * eF]


def Dg1(P, y):
    one = P.one; z = 0 * one
    y1, y2, z1, z2 = y
    eE = one - y1 - y2; eF = one - z1 - z2; m = y2 + P.c * z2; c = P.c
    return [[-P.A1 * (eE - y1), P.A1 * y1, z, z],
            [P.A2 * m, -P.A2 * (eE - m), z, -P.A2 * c * eE],
            [z, z, -P.A3 * c * (eF - z1), P.A3 * c * z1],
            [z, -P.A4 * eF, P.A4 * m, -P.A4 * (c * eF - m)]]


def jac_tilde(P, eps, X0, X2, w, X1=None):
    """Jacobian of the field in coordinates (X0, X2, w1..w4), at the point (X, w); y = h(X) + w."""
    one = P.one; z = 0 * one
    h, Dh, D2h = qss(P, X0, X2, X1)
    A, dA0, dA2 = fastA(P, X0, X2, X1)
    y = [h[i] + w[i] for i in range(4)]
    C = P.C
    DR = matmul(C, Dh, z)                         # 2x2
    Cy = [sum((C[r][j] * y[j] for j in range(4)), z) for r in range(2)]
    DhC = matmul(Dh, C, z)                        # 4x4
    Dg = Dg1(P, y)
    Dy_rho = [[Dg[i][j] - DhC[i][j] for j in range(4)] for i in range(4)]
    M = Dy_rho
    MDh = matmul(M, Dh, z)                        # 4x2
    J = zeros(6, 6, z)
    for i in range(2):
        for j in range(2):
            J[i][j] = eps * DR[i][j]
        for j in range(4):
            J[i][2 + j] = eps * C[i][j]
    for i in range(4):
        for jj, dA in enumerate((dA0, dA2)):
            Aw = sum((dA[i][k] * w[k] for k in range(4)), z)
            d2 = sum((D2h[i][jj][r] * Cy[r] for r in range(2)), z)   # (d_jj Dh) C y, component i
            J[2 + i][jj] = Aw + eps * (-d2 + MDh[i][jj])
        for j in range(4):
            J[2 + i][2 + j] = A[i][j] + eps * M[i][j]
    return J, A


def compound2(J, z):
    n = len(J); P = PAIRS6 if n == 6 else list(itertools.combinations(range(n), 2)); m = len(P)
    Cm = zeros(m, m, z)
    for a, (i, j) in enumerate(P):
        for b, (q, r) in enumerate(P):
            if (i, j) == (q, r):
                Cm[a][b] = J[i][i] + J[j][j]
            elif i == q:
                Cm[a][b] = J[j][r]
            elif j == r:
                Cm[a][b] = J[i][q]
            elif i == r:
                Cm[a][b] = -J[j][q]
            elif j == q:
                Cm[a][b] = -J[i][r]
    return Cm


def rho(P, X0, X2, y, X1=None):
    """rho = g1(y) - Dh(X) C y  (the O(1) forcing of w' = A w + eps*rho)."""
    z = 0 * P.one
    h, Dh, _ = qss(P, X0, X2, X1)
    Cy = [sum((P.C[r][j] * y[j] for j in range(4)), z) for r in range(2)]
    g = g1(P, y)
    return [g[i] - (Dh[i][0] * Cy[0] + Dh[i][1] * Cy[1]) for i in range(4)]


def jac_parts(P, X0, X2, X1=None):
    """Split of the decoupled Jacobian:  J~(eps, X, w) = Ja + eps*Jb + sum_k w_k (Jc[k] + eps*Jd[k]).
    Ja = blockdiag(0, A(X)); Jb = eps-terms at w = 0; Jc[k], Jd[k] = coefficients of w_k (k = 0..3)."""
    one = P.one; z = 0 * one
    h, Dh, D2h = qss(P, X0, X2, X1)
    A, dA0, dA2 = fastA(P, X0, X2, X1)
    C = P.C
    DR = matmul(C, Dh, z)
    DhC = matmul(Dh, C, z)
    Ch = [sum((C[r][j] * h[j] for j in range(4)), z) for r in range(2)]
    Dg_h = Dg1(P, h)
    M0 = [[Dg_h[i][j] - DhC[i][j] for j in range(4)] for i in range(4)]
    M0Dh = matmul(M0, Dh, z)
    Ja = zeros(6, 6, z); Jb = zeros(6, 6, z)
    for i in range(4):
        for j in range(4):
            Ja[2 + i][2 + j] = A[i][j]
            Jb[2 + i][2 + j] = M0[i][j]
        for jj in range(2):
            d2 = sum((D2h[i][jj][r] * Ch[r] for r in range(2)), z)
            Jb[2 + i][jj] = -d2 + M0Dh[i][jj]
    for i in range(2):
        for j in range(2):
            Jb[i][j] = DR[i][j]
        for j in range(4):
            Jb[i][2 + j] = C[i][j]
    # Dg1 is affine in y: Dg1(h + w) = Dg1(h) + L[w];  L[e_k] = Dg1(h + e_k) - Dg1(h) computed exactly from formula
    Jc = []; Jd = []
    for k in range(4):
        ek = [one if i == k else z for i in range(4)]
        Lk = Dg1_lin(P, ek)
        Cek = [C[r][k] for r in range(2)]
        LkDh = matmul(Lk, Dh, z)
        Jck = zeros(6, 6, z); Jdk = zeros(6, 6, z)
        for i in range(4):
            for jj, dA in enumerate((dA0, dA2)):
                Jck[2 + i][jj] = dA[i][k]
                d2 = sum((D2h[i][jj][r] * Cek[r] for r in range(2)), z)
                Jdk[2 + i][jj] = -d2 + LkDh[i][jj]
            for j in range(4):
                Jdk[2 + i][2 + j] = Lk[i][j]
        Jc.append(Jck); Jd.append(Jdk)
    return Ja, Jb, Jc, Jd


def Dg1_lin(P, d):
    """Linear part of y -> Dg1(y): Dg1(y + d) - Dg1(y) (Dg1 is affine in y)."""
    one = P.one; z = 0 * one
    d1, d2, d3, d4 = d
    dE = -d1 - d2; dF = -d3 - d4; dm = d2 + P.c * d4; c = P.c
    return [[-P.A1 * (dE - d1), P.A1 * d1, z, z],
            [P.A2 * dm, -P.A2 * (dE - dm), z, -P.A2 * c * dE],
            [z, z, -P.A3 * c * (dF - d3), P.A3 * c * d3],
            [z, -P.A4 * dF, P.A4 * dm, -P.A4 * (c * dF - dm)]]
