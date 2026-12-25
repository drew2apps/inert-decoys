"""Reduced fast system (layer problem) in y = (Mp, Mpp, ME, MpE, MppF, MpF) with parameter u, and the full
slow-fast system in (y, u), second example (decoy on MpF).  M, E, F are eliminated by the conservation laws:
  M = 25 - u - (Mp+Mpp+ME+MpE+MppF+MpF),  E = 8 - (ME+MpE),  F = 15 - u - (MppF+MpF).
Generic in the number type (float, mpf, arb)."""
K = (2, 1, 1, 0.25, 0.5, 0.125, 16, 4)
def free(y, u, c=None):
    Mp, Mpp, ME, MpE, MppF, MpF = y
    c = c or (lambda x: x)
    M = c(25) - u - (Mp + Mpp + ME + MpE + MppF + MpF)
    Ev = c(8) - (ME + MpE)
    Fv = c(15) - u - (MppF + MpF)
    return M, Ev, Fv
def fast(y, u, k=None, c=None):
    """f(y,u): time derivative of y in the layer problem."""
    k = k or K
    Mp, Mpp, ME, MpE, MppF, MpF = y
    M, Ev, Fv = free(y, u, c)
    v1, v2, v3, v4 = k[0]*M*Ev, k[1]*ME, k[2]*Mp*Ev, k[3]*MpE
    v5, v6, v7, v8 = k[4]*Mpp*Fv, k[5]*MppF, k[6]*Mp*Fv, k[7]*MpF
    return [v2 - v3 + v6 - v7, v4 - v5, v1 - v2, v3 - v4, v5 - v6, v7 - v8]
def jac(y, u, k=None, c=None):
    """Exact Jacobian of fast(y,u) w.r.t. y (polynomial entries)."""
    k = k or K
    Mp, Mpp, ME, MpE, MppF, MpF = y
    M, Ev, Fv = free(y, u, c)
    # partials of M, E, F w.r.t. y
    dM = [-1]*6; dE = [0, 0, -1, -1, 0, 0]; dF = [0, 0, 0, 0, -1, -1]
    e = lambda i: [1 if j == i else 0 for j in range(6)]
    # derivative of each flux w.r.t. y
    dv1 = [k[0]*(dM[j]*Ev + M*dE[j]) for j in range(6)]
    dv2 = [k[1]*e(2)[j] for j in range(6)]
    dv3 = [k[2]*(e(0)[j]*Ev + Mp*dE[j]) for j in range(6)]
    dv4 = [k[3]*e(3)[j] for j in range(6)]
    dv5 = [k[4]*(e(1)[j]*Fv + Mpp*dF[j]) for j in range(6)]
    dv6 = [k[5]*e(4)[j] for j in range(6)]
    dv7 = [k[6]*(e(0)[j]*Fv + Mp*dF[j]) for j in range(6)]
    dv8 = [k[7]*e(5)[j] for j in range(6)]
    rows = [[dv2[j] - dv3[j] + dv6[j] - dv7[j] for j in range(6)],
            [dv4[j] - dv5[j] for j in range(6)],
            [dv1[j] - dv2[j] for j in range(6)],
            [dv3[j] - dv4[j] for j in range(6)],
            [dv5[j] - dv6[j] for j in range(6)],
            [dv7[j] - dv8[j] for j in range(6)]]
    return rows
def dfdu(y, u, k=None, c=None):
    """partial f / partial u (M and E each decrease by 1 per unit u)."""
    k = k or K
    Mp, Mpp, ME, MpE, MppF, MpF = y
    M, Ev, Fv = free(y, u, c)
    dv1 = k[0]*(-Ev - M); dv3 = k[2]*(-Mp)
    return [-dv3, 0*dv1, dv1, dv3, 0*dv1, 0*dv1]
def full(y, u, eps, k=None, c=None, kon=1/148, koff=1/74, Zt=16):
    """slow-fast system: y' = f(y,u) - eps*w e_MpE, u' = eps*w, w = kon*MpE*(Zt-u) - koff*u."""
    f = fast(y, u, k, c)
    w = kon*y[3]*(Zt - u) - koff*u
    f[3] = f[3] - eps*w
    return f, eps*w
