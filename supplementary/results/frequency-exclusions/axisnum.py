"""Numeric (computed) margins for the axis statements of zeta = D/R:
 (I) at positive roots u of G1 (Re zeta = 0): K1 < 0 ? report max of K1*sc/(|K1 terms| scale)
 (II) at positive roots u of K1 (Im zeta = 0): G1 > 0 ? report min of normalised G1."""
import sys, numpy as np, plib
net, X, LR, NS = sys.argv[1], sys.argv[2], float(sys.argv[3]), int(sys.argv[4])
Nm = plib.Num(net, X); m = Nm.m; nv = Nm.nv; i = Nm.i; rng = np.random.default_rng(13)
P = np.polynomial.polynomial
def eo(co):
    mdeg = len(co) - 1; Pe = np.zeros(mdeg // 2 + 2); Po = np.zeros(mdeg // 2 + 2)
    for k, c in enumerate(co):
        e = mdeg - k
        if e % 2 == 0: Pe[e // 2] += c * (-1) ** (e // 2)
        else: Po[(e - 1) // 2] += c * (-1) ** ((e - 1) // 2)
    return Pe, Po
worstI = (-9, None); worstII = (9, None); nI = nII = 0
for ch in range(0, NS, 2000):
    lg = rng.uniform(-LR, LR, size=(2000, nv)); lg[:, i] = 0; lg[:, -1] = 0
    bb, dd = Nm.coeffs(lg)
    for s in range(2000):
        b = bb[s]; d = dd[s].copy(); d[0] = 0; sc = abs(b[1])
        Re, Ro = eo(b); De, Do = eo(d)
        G1 = P.polyadd(P.polymul(Re, De), P.polymulx(P.polymul(Ro, Do)))
        K1 = P.polysub(P.polymul(Do, Re), P.polymul(De, Ro))
        # absolute-value companions for normalisation
        aG = P.polyadd(P.polymul(np.abs(Re), np.abs(De)), P.polymulx(P.polymul(np.abs(Ro), np.abs(Do))))
        aK = P.polyadd(P.polymul(np.abs(Do), np.abs(Re)), P.polymul(np.abs(De), np.abs(Ro)))
        for u in np.roots(G1[::-1]) if np.any(G1) else []:
            if abs(u.imag) < 1e-9 * abs(u) and u.real > 0:
                u = u.real; nI += 1; v = P.polyval(u, K1) / P.polyval(u, aK)
                if v > worstI[0]: worstI = (v, lg[s].copy(), u / sc ** 2)
        for u in np.roots(K1[::-1]) if np.any(K1) else []:
            if abs(u.imag) < 1e-9 * abs(u) and u.real > 0:
                u = u.real; nII += 1; v = P.polyval(u, G1) / P.polyval(u, aG)
                if v < worstII[0]: worstII = (v, lg[s].copy(), u / sc ** 2)
names = Nm.names
print(net, X, 'LR', LR, '(I) roots of G1:', nI, 'max normalised K1 there', worstI[0], 'u/sc^2', worstI[2])
print('   at', {names[k]: round(float(worstI[1][k]), 2) for k in range(nv - 1)} if worstI[1] is not None else None)
print(net, X, '(II) roots of K1:', nII, 'min normalised G1 there', worstII[0], 'u/sc^2', worstII[2])
print('   at', {names[k]: round(float(worstII[1][k]), 2) for k in range(nv - 1)} if worstII[1] is not None else None)
