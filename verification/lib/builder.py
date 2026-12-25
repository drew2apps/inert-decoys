"""Builder 1 (the package's polynomial builder).

For a network of lib/network.py:  a_k = E_k(-J) = sum of the k x k principal minors of -J, each computed by memoised
Laplace expansion over python-flint fmpz_mpoly.  Checks: a_k = 0 for k > 6 (the factor lambda^3), a_k affine in hM.
Returns r_k = a_k at hM = 0 and D_k = d a_k / d hM  (k = 0..6), as flint polynomials in the variables
c0.., hMp, hMpp, hE, hF, hME, hMpE, hMppF, hMpF  (hM removed).

Usage:  python3 -I builder.py DFC|DFC_R      (prints term counts)
"""
import sys, itertools
import flint
import os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from lib import network as NW


def build_a(net):
    rx, cyc, N, Y = NW.matrices(net)
    nm = NW.names(net)
    ctx = flint.fmpz_mpoly_ctx.get(tuple(nm), 'lex')
    g = ctx.gens()
    nc = len(cyc)
    n = len(NW.SPECIES)
    zero = ctx.from_dict({})
    one = zero + 1
    v = [zero] * len(rx)
    for j, cy in enumerate(cyc):
        for k in cy:
            v[k] = v[k] + g[j]
    mJ = [[zero] * n for _ in range(n)]          # -J, J = N diag(v) Y^T diag(h)
    for i in range(n):
        for s in range(n):
            acc = zero
            for k in range(len(rx)):
                if N[i][k] and Y[s][k]:
                    acc = acc + (N[i][k] * Y[s][k]) * v[k]
            mJ[i][s] = -(acc * g[nc + s])
    memo = {}

    def det(rows, cols):
        if not rows:
            return one
        key = (rows, cols)
        if key in memo:
            return memo[key]
        r0, rest, acc = rows[0], rows[1:], zero
        for t, c in enumerate(cols):
            e = mJ[r0][c]
            if e == 0:
                continue
            sub = det(rest, cols[:t] + cols[t + 1:])
            acc = acc + (e * sub if t % 2 == 0 else -(e * sub))
        memo[key] = acc
        return acc
    a = []
    for k in range(n + 1):
        acc = zero
        for S in itertools.combinations(range(n), k):
            acc = acc + det(S, S)
        a.append(acc)
    assert all(a[k] == 0 for k in range(7, n + 1)), 'expected the factor lambda^3 (rank 6)'
    return nm, ctx, a


def build(net, order='lex', X='M'):
    """returns (ctx, names, r, D): flint polynomials without hX (default X = M, the decoy target);
    r_k = a_k at hX = 0 and D_k = d a_k / d hX (a_k is checked to be affine in hX)."""
    nm, ctx0, a = build_a(net)
    iM = nm.index('h' + X)
    keep = [x for x in nm if x != 'h' + X]
    ctx = flint.fmpz_mpoly_ctx.get(tuple(keep), order)
    r, D = [], []
    for k in range(7):
        dr, dd = {}, {}
        for e, c in a[k].to_dict().items():
            e2 = tuple(int(e[i]) for i in range(len(nm)) if i != iM)
            if e[iM] == 0:
                dr[e2] = int(c)
            elif e[iM] == 1:
                dd[e2] = int(c)
            else:
                raise ValueError('characteristic polynomial not affine in h' + X)
        r.append(ctx.from_dict(dr))
        D.append(ctx.from_dict(dd))
    assert r[0] == 1 and D[0] == 0
    return ctx, keep, r, D


if __name__ == '__main__':
    net = sys.argv[1] if len(sys.argv) > 1 else 'DFC'
    ctx, keep, r, D = build(net)
    print(net, keep)
    print(' r terms', [len(p) for p in r], ' D terms', [len(p) for p in D])
