"""Builder 2 (independent): numeric characteristic polynomial modulo a prime, no symbolic algebra, no flint.

The reaction lists are typed here a second time on purpose (not imported from network.py), so a typo in either copy
shows up as a disagreement.  At a point (c, h) mod p: Jacobian mod p, det(sI - J) at 10 values of s by Gaussian
elimination, Lagrange interpolation; r = value at hM = 0, D = value(hM = 1) - value(hM = 0), affinity checked at hM = 2.
"""
SP = ['M', 'Mp', 'Mpp', 'E', 'F', 'ME', 'MpE', 'MppF', 'MpF']
IX = {s: i for i, s in enumerate(SP)}


def reactions(net, c):
    """list of (reactants, products, rate in flux coordinates)."""
    if net == 'DFC':
        c0, c1 = c
        R = [(('M', 'E'), ('ME',), c0), (('ME',), ('Mp', 'E'), c0),
             (('Mp', 'E'), ('MpE',), c1), (('MpE',), ('Mpp', 'E'), c1),
             (('Mpp', 'F'), ('MppF',), c1), (('MppF',), ('Mp', 'F'), c1),
             (('Mp', 'F'), ('MpF',), c0), (('MpF',), ('M', 'F'), c0)]
        return R
    c0, c1, c2, c3, c4, c5 = c
    # forward binding steps carry the cycle flux plus the reversible cycle; unbinding steps carry only the latter
    return [(('M', 'E'), ('ME',), c0 + c2), (('ME',), ('Mp', 'E'), c0),
            (('Mp', 'E'), ('MpE',), c1 + c3), (('MpE',), ('Mpp', 'E'), c1),
            (('Mpp', 'F'), ('MppF',), c1 + c4), (('MppF',), ('Mp', 'F'), c1),
            (('Mp', 'F'), ('MpF',), c0 + c5), (('MpF',), ('M', 'F'), c0),
            (('ME',), ('M', 'E'), c2), (('MpE',), ('Mp', 'E'), c3),
            (('MppF',), ('Mpp', 'F'), c4), (('MpF',), ('Mp', 'F'), c5)]


def jac_mod(net, c, h, p):
    J = [[0] * 9 for _ in range(9)]
    for lhs, rhs, v in reactions(net, c):
        for s in set(lhs):
            col = IX[s]
            d = v * lhs.count(s) * h[col] % p
            for t in lhs:
                J[IX[t]][col] = (J[IX[t]][col] - d) % p
            for t in rhs:
                J[IX[t]][col] = (J[IX[t]][col] + d) % p
    return J


def det_mod(A, p):
    A = [row[:] for row in A]
    n, d = len(A), 1
    for i in range(n):
        piv = next((k for k in range(i, n) if A[k][i] % p), None)
        if piv is None:
            return 0
        if piv != i:
            A[i], A[piv] = A[piv], A[i]
            d = -d
        d = d * A[i][i] % p
        inv = pow(A[i][i], p - 2, p)
        for k in range(i + 1, n):
            f = A[k][i] * inv % p
            if f:
                for j in range(i, n):
                    A[k][j] = (A[k][j] - f * A[i][j]) % p
    return d % p


def interp(xs, ys, p):
    n = len(xs)
    coef = [0] * n
    for i in range(n):
        num, den = [1], 1
        for j in range(n):
            if j == i:
                continue
            num = [(a - xs[j] * b) % p for a, b in zip([0] + num, num + [0])]
            den = den * (xs[i] - xs[j]) % p
        f = ys[i] * pow(den, p - 2, p) % p
        for k in range(n):
            coef[k] = (coef[k] + f * num[k]) % p
    return coef


def charpoly_mod(net, c, h8, hM, p):
    """coefficients a_0..a_6 (a_k of s^(9-k)) of det(sI - J) mod p; checks the factor s^3."""
    h = [hM % p] + [x % p for x in h8]
    J = jac_mod(net, [x % p for x in c], h, p)
    xs = list(range(1, 11))
    ys = [det_mod([[((s if i == j else 0) - J[i][j]) % p for j in range(9)] for i in range(9)], p) for s in xs]
    co = interp(xs, ys, p)            # low -> high, degree 9
    assert co[0] == co[1] == co[2] == 0, 'expected the factor s^3'
    return [co[9 - k] for k in range(7)]


def rD_mod(net, c, h8, p):
    """r_k, D_k (k = 0..6) mod p at the point; affinity in hM checked at hM = 2."""
    a0 = charpoly_mod(net, c, h8, 0, p)
    a1 = charpoly_mod(net, c, h8, 1, p)
    a2 = charpoly_mod(net, c, h8, 2, p)
    D = [(u - v) % p for u, v in zip(a1, a0)]
    assert all((w - u - 2 * d) % p == 0 for w, u, d in zip(a2, a0, D)), 'not affine in hM'
    return a0, D
