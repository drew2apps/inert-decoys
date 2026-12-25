"""Second-order decoupling: w~ = y - h(X) - eps*h1(X) with h1 = -A(X)^{-1} rho(X, h(X)) (first-order slow-manifold
correction; rho = g1 - Dh C y as in model.py).  Exact algebra (see THEOREM_EXPLICIT.md, Section 6):

  X'  = eps C (h + eps h1 + w~)
  w~' = A w~ + eps F,   F = E(h)(eps h1 + w~) + quad(eps h1 + w~) - eps Dh1 C (h + eps h1 + w~),
        E(h) = Dg1(h) - Dh C,  quad = homogeneous quadratic part of g1.
Jacobian in (X, w~) with w~ = eps^2 * rhat o v:  J~ = sum_{k=0..4} eps^k J_k(v), J_k affine in v:
  SS: k1 DR, k2 C Dh1;  SF: k1 C;  FF: k0 A, k1 E(h), k2 L(h1) - Dh1 C, k3 L(rhat v)
  FS: k2 (dA)(rhat v) + L(h1) Dh - (D2h)[C h1] + Dg1(h) Dh1 - (D2h1)[C h] - Dh C Dh1 - Dh1 C Dh
      k3 L(rhat v) Dh - (D2h)[C rhat v] + L(h1) Dh1 - (D2h1)[C h1] - Dh1 C Dh1
      k4 L(rhat v) Dh1 - (D2h1)[C rhat v]
  (L = linear part of y -> Dg1(y); the O(eps) fast<-slow coupling cancels identically by A h1 = -g1(h) + Dh C h.)
"""
from model import zeros, matmul, Dg1, Dg1_lin, g1, fastA
from taylor import Jet


def quad(P, d):
    """homogeneous quadratic part of g1:  g1(h + d) - g1(h) = Dg1(h) d + quad(d)."""
    d1, d2, d3, d4 = d
    m = d2 + P.c * d4
    return [P.A1 * d1 * (d1 + d2), P.A2 * m * (d1 + d2), P.A3 * P.c * d3 * (d3 + d4), P.A4 * m * (d3 + d4)]


def second_order(P, X0, X2, X1):
    """returns dict with h, Dh, D2h, h1, Dh1, D2h1 (scalars of P's type) at the box/point."""
    one = P.one; z = 0 * one
    x0 = Jet.var(X0, 0, 3, z, one); x2 = Jet.var(X2, 1, 3, z, one)
    x1 = Jet.const(X1, 3, z); x1.c[(1, 0)] = -one; x1.c[(0, 1)] = -one
    hj = []
    for (u, v) in [(x0 * (P.A1 / P.kE1), x1 * (P.A2 / P.kE2)), (x2 * (P.A3 / P.kF1), x1 * (P.A4 / P.kF2))]:
        rZ = (u + v + one).recip()
        hj += [u * rZ, v * rZ]
    Dhj = [[hj[i].deriv(j) for j in range(2)] for i in range(4)]          # order-2 jets
    h2 = [hj[i].trunc(2) for i in range(4)]
    # rho_h = g1(h) - Dh C h  (order-2 jets)
    C = P.C
    Ch = [sum((h2[j] * C[r][j] for j in range(4)), Jet.const(z, 2, z)) for r in range(2)]
    gj = g1(P, h2)
    rho = [gj[i] - (Dhj[i][0] * Ch[0] + Dhj[i][1] * Ch[1]) for i in range(4)]
    # A(X) jets (order 2) and h1 = -A^{-1} rho blockwise
    a0 = x0.trunc(2); a2 = x2.trunc(2); a1 = x1.trunc(2)
    al, ga = a0 * P.A1, a1 * P.A2
    al2, ga2 = a2 * P.A3, a1 * P.A4
    h1 = []
    for (al_, ga_, k1, k2, r1, r2) in [(al, ga, P.kE1, P.kE2, rho[0], rho[1]), (al2, ga2, P.kF1, P.kF2, rho[2], rho[3])]:
        # A_blk = [[-al-k1, -al], [-ga, -ga-k2]] ; det = (al+k1)(ga+k2) - al*ga = k1*ga + k2*al + k1*k2
        det = ga_ * k1 + al_ * k2 + k1 * k2
        rdet = det.recip()
        # A^{-1} = (1/det) [[-ga-k2, al], [ga, -al-k1]]
        x_ = (r1 * (-(ga_ + k2)) + r2 * al_) * rdet
        y_ = (r1 * ga_ - r2 * (al_ + k1)) * rdet
        h1 += [-x_, -y_]
    out = dict(h=[j.val() for j in hj], Dh=[j.grad() for j in hj], D2h=[j.hess() for j in hj],
               h1=[j.val() for j in h1], Dh1=[j.grad() for j in h1], D2h1=[j.hess() for j in h1])
    return out


def _D2C(D2, Cz, z):
    """matrix (4x2) with column j: sum_r D2[i][j][r] * (Cz)_r."""
    return [[D2[i][j][0] * Cz[0] + D2[i][j][1] * Cz[1] for j in range(2)] for i in range(4)]


def jac2_parts(P, X0, X2, X1, so=None):
    """J_k0 (k = 0..4) and J_km (coefficient of v_m, rhat set to 1: caller scales), as 6x6 lists.
    Returns (J0, [J1..J4 constant parts], [[J_k,m for m] for k in 0..4])."""
    one = P.one; z = 0 * one
    if so is None:
        so = second_order(P, X0, X2, X1)
    h, Dh, D2h, h1, Dh1, D2h1 = (so[k] for k in ('h', 'Dh', 'D2h', 'h1', 'Dh1', 'D2h1'))
    A, dA0, dA2 = fastA(P, X0, X2, X1)
    C = P.C
    DhC = matmul(Dh, C, z); Dh1C = matmul(Dh1, C, z)
    Dg_h = Dg1(P, h); Lh1 = Dg1_lin(P, h1)
    E = [[Dg_h[i][j] - DhC[i][j] for j in range(4)] for i in range(4)]
    Ch = [sum((C[r][j] * h[j] for j in range(4)), z) for r in range(2)]
    Ch1 = [sum((C[r][j] * h1[j] for j in range(4)), z) for r in range(2)]
    J = [zeros(6, 6, z) for _ in range(5)]
    # k = 0
    for i in range(4):
        for j in range(4):
            J[0][2 + i][2 + j] = A[i][j]
    # k = 1
    DR = matmul(C, Dh, z)
    for i in range(2):
        for j in range(2):
            J[1][i][j] = DR[i][j]
        for j in range(4):
            J[1][i][2 + j] = C[i][j]
    for i in range(4):
        for j in range(4):
            J[1][2 + i][2 + j] = E[i][j]
    # k = 2 (constant part)
    CDh1 = matmul(C, Dh1, z)
    for i in range(2):
        for j in range(2):
            J[2][i][j] = CDh1[i][j]
    for i in range(4):
        for j in range(4):
            J[2][2 + i][2 + j] = Lh1[i][j] - Dh1C[i][j]
    t1 = matmul(Lh1, Dh, z); t2 = _D2C(D2h, Ch1, z); t3 = matmul(Dg_h, Dh1, z); t4 = _D2C(D2h1, Ch, z)
    t5 = matmul(DhC, Dh1, z); t6 = matmul(Dh1C, Dh, z)
    for i in range(4):
        for j in range(2):
            J[2][2 + i][j] = t1[i][j] - t2[i][j] + t3[i][j] - t4[i][j] - t5[i][j] - t6[i][j]
    # k = 3 (constant part)
    s1 = matmul(Lh1, Dh1, z); s2 = _D2C(D2h1, Ch1, z); s3 = matmul(Dh1C, Dh1, z)
    for i in range(4):
        for j in range(2):
            J[3][2 + i][j] = s1[i][j] - s2[i][j] - s3[i][j]
    # v-dependent parts (rhat = 1): k=2: dA e_m ; k=3: L(e_m) Dh - D2h[C e_m] in FS, L(e_m) in FF ; k=4: L(e_m) Dh1 - D2h1[C e_m]
    Jv = [[None] * 4 for _ in range(5)]
    for m in range(4):
        em = [one if i == m else z for i in range(4)]
        Lm = Dg1_lin(P, em)
        Cem = [C[r][m] for r in range(2)]
        K2 = zeros(6, 6, z); K3 = zeros(6, 6, z); K4 = zeros(6, 6, z)
        LmDh = matmul(Lm, Dh, z); LmDh1 = matmul(Lm, Dh1, z); q1 = _D2C(D2h, Cem, z); q2 = _D2C(D2h1, Cem, z)
        for i in range(4):
            K2[2 + i][0] = dA0[i][m]; K2[2 + i][1] = dA2[i][m]
            for j in range(2):
                K3[2 + i][j] = LmDh[i][j] - q1[i][j]
                K4[2 + i][j] = LmDh1[i][j] - q2[i][j]
            for j in range(4):
                K3[2 + i][2 + j] = Lm[i][j]
        Jv[2][m] = K2; Jv[3][m] = K3; Jv[4][m] = K4
    return J, Jv, so


def F_over_eps(P, so, eps, w_over_eps2):
    """F/eps at (X, w~ = eps^2 * w_over_eps2) for eps possibly an interval [0, eps*]:
       F/eps = E(h)(h1 + eps*W) + eps*quad(h1 + eps*W) - Dh1 C (h + eps h1 + eps^2 W),  W = w_over_eps2."""
    z = 0 * P.one
    h, Dh, h1, Dh1 = so['h'], so['Dh'], so['h1'], so['Dh1']
    C = P.C
    DhC = matmul(Dh, C, z); Dg_h = Dg1(P, h)
    d = [h1[i] + eps * w_over_eps2[i] for i in range(4)]
    Ed = [sum(((Dg_h[i][j] - DhC[i][j]) * d[j] for j in range(4)), z) for i in range(4)]
    qd = quad(P, d)
    y = [h[i] + eps * h1[i] + eps * eps * w_over_eps2[i] for i in range(4)]
    Cy = [sum((C[r][j] * y[j] for j in range(4)), z) for r in range(2)]
    return [Ed[i] + eps * qd[i] - (Dh1[i][0] * Cy[0] + Dh1[i][1] * Cy[1]) for i in range(4)]


def F_over_eps_outer(P, so, eps, W0):
    """F/eps when w~ = eps * W0 (first absorption step, W0 = O(1)):
       F/eps = E(h)(h1 + W0) + eps*quad(h1 + W0) - Dh1 C (h + eps h1 + eps W0)."""
    z = 0 * P.one
    h, Dh, h1, Dh1 = so['h'], so['Dh'], so['h1'], so['Dh1']
    C = P.C
    DhC = matmul(Dh, C, z); Dg_h = Dg1(P, h)
    d = [h1[i] + W0[i] for i in range(4)]
    Ed = [sum(((Dg_h[i][j] - DhC[i][j]) * d[j] for j in range(4)), z) for i in range(4)]
    qd = quad(P, d)
    y = [h[i] + eps * h1[i] + eps * W0[i] for i in range(4)]
    Cy = [sum((C[r][j] * y[j] for j in range(4)), z) for r in range(2)]
    return [Ed[i] + eps * qd[i] - (Dh1[i][0] * Cy[0] + Dh1[i][1] * Cy[1]) for i in range(4)]
