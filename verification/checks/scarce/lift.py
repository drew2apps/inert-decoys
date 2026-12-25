"""Lifted polyhedral norm on Lambda^2 R^6 and the structured (Doeblin) part of the compound matrix.

xi in Lambda^2 R^6 (basis PAIRS6).  Lift M: R^15 -> R^24:
  [0]        SS = xi_(0,1)
  [1..6]     SF, slow X0:  C xi_(0,2..3)  (kinase, 3 comps: ME, MpE, E) ; C xi_(0,4..5) (phosphatase: MppF, MpF, F)
  [7..12]    SF, slow X2:  same with xi_(1,.)
  [13]       FF  E^E  = xi_(2,3)
  [14]       FF  F^F  = xi_(4,5)
  [15..23]   FF  E(x)F: Y = C X C^T, X = [[xi_(2,4), xi_(2,5)], [xi_(3,4), xi_(3,5)]], row-major
with C = [[1,0],[0,1],[-1,-1]] (zero-sum lift: v -> (v1, v2, -v1-v2)); N(v) = |Cv|_1 is the Doeblin norm.
The norm used is ||xi|| = sum_r W_r |(M xi)_r|.
Structured part: J_struct = blockdiag(0_2, A(X)) with A = blockdiag(A_E, A_F).  M J_struct^[2] = H M with H built
from the Metzler matrices H_E = Q_E^T - kE e_free 1^T, H_F likewise (column sums exactly -kE, -kF).
"""
from model import PAIRS6, zeros

IDX = {p: i for i, p in enumerate(PAIRS6)}
CL = [[1, 0], [0, 1], [-1, -1]]
CP = [[1, 0, 0], [0, 1, 0]]          # a left inverse of CL (CP CL = I)


def lift_matrices(one):
    z = 0 * one
    M = zeros(24, 15, z); Mp = zeros(15, 24, z)
    M[0][IDX[(0, 1)]] = one; Mp[IDX[(0, 1)]][0] = one
    for s, base in ((0, 1), (1, 7)):
        for blk, fast in ((0, (2, 3)), (1, (4, 5))):
            for a in range(3):
                for b in range(2):
                    M[base + 3 * blk + a][IDX[(s, fast[b])]] = one * CL[a][b]
            for b in range(2):
                for a in range(3):
                    Mp[IDX[(s, fast[b])]][base + 3 * blk + a] = one * CP[b][a]
    M[13][IDX[(2, 3)]] = one; Mp[IDX[(2, 3)]][13] = one
    M[14][IDX[(4, 5)]] = one; Mp[IDX[(4, 5)]][14] = one
    E, F = (2, 3), (4, 5)
    for a in range(3):
        for b in range(3):
            r = 15 + 3 * a + b
            for i in range(2):
                for j in range(2):
                    M[r][IDX[(E[i], F[j])]] = M[r][IDX[(E[i], F[j])]] + one * CL[a][i] * CL[b][j]
                    Mp[IDX[(E[i], F[j])]][r] = Mp[IDX[(E[i], F[j])]][r] + one * CP[i][a] * CP[j][b]
    return M, Mp


def H_chain(al, ga, k1, k2, kk, z):
    """Metzler H = Q^T - kk e_free 1^T for the chain free -> s1 (rate al), free -> s2 (ga), s1 -> free (k1),
    s2 -> free (k2); state order (s1, s2, free).  Requires kk <= min(k1, k2)."""
    return [[-k1, z, al], [z, -k2, ga], [k1 - kk, k2 - kk, -al - ga - kk]]


def H_struct(P, X0, X2, X1=None):
    one = P.one; z = 0 * one
    if X1 is None: X1 = one - X0 - X2
    HE = H_chain(P.A1 * X0, P.A2 * X1, P.kE1, P.kE2, P.kE, z)
    HF = H_chain(P.A3 * X2, P.A4 * X1, P.kF1, P.kF2, P.kF, z)
    H = zeros(24, 24, z)
    for base in (1, 7):
        for a in range(3):
            for b in range(3):
                H[base + a][base + b] = HE[a][b]
                H[base + 3 + a][base + 3 + b] = HF[a][b]
    # E^E: trace of A_E ; F^F: trace of A_F
    H[13][13] = -(P.A1 * X0 + P.kE1 + P.A2 * X1 + P.kE2)
    H[14][14] = -(P.A3 * X2 + P.kF1 + P.A4 * X1 + P.kF2)
    I3 = [[one if i == j else z for j in range(3)] for i in range(3)]
    for a in range(3):
        for b in range(3):
            for a2 in range(3):
                for b2 in range(3):
                    v = HE[a][a2] * I3[b][b2] + I3[a][a2] * HF[b][b2]
                    if v != 0:
                        H[15 + 3 * a + b][15 + 3 * a2 + b2] = v
    return H
