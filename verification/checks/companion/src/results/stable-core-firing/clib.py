"""earlier study `stable-core-firing`: symbolic setup for the converse D'.
p_red(l) = l^6 + a1 l^5 + ... + a6 (core, conservation factor removed), r_red = p_red|_{h_X=0}, D = d p_red / d h_X.
At l = i w (u = w^2): P = Pe(u) + i w Po(u), Pe = a6 - a4 u + a2 u^2 - u^3, Po = a5 - a3 u + a1 u^2.
w = P/Q in open 2nd quadrant <=> G := Pe Qe + u Po Qo < 0 and K := Po Qe - Pe Qo > 0.
"""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sys, itertools
from fractions import Fraction as Fr
import flint
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'decoy-criterion'))
import qlib

def setup(net):
    sp, rx, cyc = qlib.NETS[net]
    N, Y = qlib.matrices(sp, rx)
    n, nr = len(sp), len(rx)
    hn = ['h' + s for s in sp]
    cn = ['c%d' % (j + 1) for j in range(len(cyc))]
    ctx = flint.fmpz_mpoly_ctx.get(tuple(hn + cn + ['u']), 'degrevlex')
    g = ctx.gens()
    H = g[:n]; C = g[n:n + len(cyc)]; U = g[-1]
    v = [ctx.from_dict({}) for _ in range(nr)]
    for cj, mode in zip(C, cyc):
        for r in mode:
            v[r] = v[r] + cj
    # M = N diag(v) Y^T (entries linear in c)
    M = [[sum((v[r] * (N[i][r] * Y[j][r]) for r in range(nr) if N[i][r] * Y[j][r] != 0), ctx.from_dict({})) for j in range(n)] for i in range(n)]
    return dict(sp=sp, n=n, ctx=ctx, H=H, C=C, U=U, M=M, hn=hn, cn=cn)

def det(m, ctx):
    k = len(m)
    if k == 0:
        return ctx.from_dict({(0,) * ctx.nvars(): 1})
    if k == 1:
        return m[0][0]
    s = ctx.from_dict({})
    for j in range(k):
        if m[0][j] == 0:
            continue
        sub = [row[:j] + row[j + 1:] for row in m[1:]]
        t = m[0][j] * det(sub, ctx)
        s = s + t if j % 2 == 0 else s - t
    return s

def coeffs(S):
    """a_k = (-1)^k E_k(J), E_k = sum_S det(M_SS) prod h_S; returns [a0=1,a1..an]."""
    n, ctx, M, H = S['n'], S['ctx'], S['M'], S['H']
    one = ctx.from_dict({(0,) * ctx.nvars(): 1})
    a = [one]
    for k in range(1, n + 1):
        E = ctx.from_dict({})
        for sub in itertools.combinations(range(n), k):
            d = det([[M[i][j] for j in sub] for i in sub], ctx)
            if d != 0:
                hp = one
                for i in sub:
                    hp = hp * H[i]
                E = E + d * hp
        a.append(E if k % 2 == 0 else -E)
    return a

def reduce(a):
    """drop trailing zero coefficients (conservation laws); return [1,a1..am]."""
    while a[-1] == 0:
        a.pop()
    return a

def subs0(f, S, var):
    i = S['hn'].index(var) if var in S['hn'] else None
    return f.compose(*[S['ctx'].from_dict({}) if j == i else g for j, g in enumerate(S['ctx'].gens())])

def eo(a, U):
    """even/odd parts at l = i w for monic degree-m poly a=[1,a1..am]."""
    m = len(a) - 1
    Pe = 0 * U; Po = 0 * U
    for k, c in enumerate(a):      # term c * l^(m-k)
        e = m - k
        if e % 2 == 0:
            Pe = Pe + c * U ** (e // 2) * (-1) ** (e // 2)
        else:
            Po = Po + c * U ** ((e - 1) // 2) * (-1) ** ((e - 1) // 2)
    return Pe, Po
