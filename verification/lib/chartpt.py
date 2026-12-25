# Plain-Python evaluation (mod 2^61-1, no flint) of the chart maps of regchart.py at a point of the fresh
# variables, for exact identity checks:  image(X) == G(chart(X)) * prod(den_i(X)^d_i)  (Schwartz-Zippel).
P61 = 2 ** 61 - 1
def inv(a): return pow(a % P61, P61 - 2, P61)
NEW = ['c0', 'c1', 'hMp', 'hMpp', 'hE', 'hF', 'hME', 'hMpE', 'hMppF', 'hMpF', 's', 'u', 'v', 'sig']
def evd(d, x):
    s = 0
    for e, c in d.items():
        t = int(c) % P61
        for xi, k in zip(x, e):
            if k: t = t * pow(xi, int(k), P61) % P61
        s = (s + t) % P61
    return s
def gs(P, Q, e, f, y, z, m):
    g1 = (P*Q*(e*z+f*z-m*y-m*z-y*z) + P*(e*f*z+e*y*z-2*f*m*y-f*m*z-m*y*z) + Q*(e*f*z-f*m*y-m*y*z)) % P61
    g0 = (P*Q*(e*z+f*z+z*z) + P*e*f*z + Q*(e*f*z+e*z*z)) % P61
    kap = (P*Q*z + P*(f*z+y*z) + Q*f*z) % P61
    return g0, g1, kap
def rhs(case, d, X, ds):
    """G slice d (keys over the 10 names without hM) at the chart point of X (dict over NEW), times denominators."""
    c0, c1, P, Q = X['c0'], X['c1'], X['hMp'], X['hMpp']; u, v, t = X['u'], X['v'], X['sig']; m, z = X['hME'], X['hMpF']
    if case == 'A':
        f = X['hF']; y = (f + u) % P61
        _, g1e0, kap = gs(P, Q, 0, f, y, z, m); nu = (-g1e0) % P61       # nu = e*kap - g1 has no e
        e = (nu + v) * inv(kap) % P61; g0, g1, _ = gs(P, Q, e, f, y, z, m)
        s = (g0 + t) * inv(g1) % P61; dens = [z, g1, kap]
    else:
        y = X['hMppF']; f = (y + u) % P61; e = (m * (u + y + z) + v) * inv(z) % P61
        g0, g1, kap = gs(P, Q, e, f, y, z, m)
        den = g1 * (e + m) * u * (1 + t) % P61
        s = (g0 * (e + m) * u + g1 * (e * f + 2 * e * z) * t) * inv(den) % P61; dens = [z, den, z]
    q = m * y * s * inv(z) % P61
    val = evd(d, [c0, c1, P, Q, e, f, m, q, y, z])
    for dn, k in zip(dens, ds): val = val * pow(dn, k, P61) % P61
    return val
