"""Exact root-locus polynomials for species X (h_X eliminated): b_k, d_k, Re,Ro,De,Do, G1, K1, |R|^2, V, N2."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import clib
def polys(net, X):
    S = clib.setup(net); a = clib.reduce(clib.coeffs(S)); m = len(a) - 1
    ctx = S['ctx']; g = ctx.gens(); i = S['sp'].index(X); hX = g[i]; U = S['U']
    zero = ctx.from_dict({})
    b = []; d = []
    for x in a:
        dd = x.derivative(i)
        bb = x - hX * dd
        b.append(bb); d.append(dd)
    Re, Ro = clib.eo(b, U)
    # D = sum_k d_k l^(m-k), k>=1 (d_0 = 0)
    De, Do = clib.eo([zero] + d[1:], U) if False else eo0(d, U, m)
    G1 = Re * De + U * Ro * Do
    K1 = Do * Re - De * Ro
    R2 = Re * Re + U * Ro * Ro
    b6, d6 = b[m], d[m]
    V = b6 * G1 - d6 * R2
    N2 = b6 * b[m - 2] * d6 - b6 * b6 * d[m - 2] + b6 * b[m - 1] * d[m - 1] - d6 * b[m - 1] ** 2
    return dict(S=S, b=b, d=d, Re=Re, Ro=Ro, De=De, Do=Do, G1=G1, K1=K1, R2=R2, V=V, N2=N2, m=m, i=i)
def eo0(d, U, m):
    Pe = 0 * U; Po = 0 * U
    for k in range(1, m + 1):
        e = m - k
        if e % 2 == 0: Pe = Pe + d[k] * U ** (e // 2) * (-1) ** (e // 2)
        else: Po = Po + d[k] * U ** ((e - 1) // 2) * (-1) ** ((e - 1) // 2)
    return Pe, Po
if __name__ == '__main__':
    import sys
    net = sys.argv[1]
    for X in clib.qlib.NETS[net][0]:
        P = polys(net, X)
        ng = lambda f: sum(1 for c in f.coeffs() if c < 0)
        print(X, 'b6', len(P['b'][P['m']]), ng(P['b'][P['m']]), 'd6', len(P['d'][P['m']]), ng(P['d'][P['m']]),
              'G1', len(P['G1']), ng(P['G1']), 'K1', len(P['K1']), ng(P['K1']), 'V', len(P['V']), ng(P['V']), 'N2', len(P['N2']), ng(P['N2']))
