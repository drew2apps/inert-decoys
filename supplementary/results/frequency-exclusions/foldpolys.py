"""Fold-state polynomials (all h free incl. h_X; equality a6 = 0 used via a free multiplier).
Phi_f = P/R at a state with a6 = 0: P = l * Pt, Pt = l^5 + a1 l^4 + ... + a5; R = P - h_X D (clamped).
Fold fires <=> Pt/R in open Q1 <=> F1 > 0 and F2 > 0, F1 = Re(Pt conj R), F2 = Im(Pt conj R)/w.
Dehomogenisation: every a_k is bihomogeneous of degree (k, k) in (h, c) and u has weight (2, 2), so c1 = 1 and one
h_ref = 1 lose no generality for sign statements."""
import plib, flint
def fold(net, X, href='hMp'):
    S, a, b, d, m, i = plib.bd(net, X); U = S['U']
    Pt = a[:m]                      # a0..a5 (a6 dropped: a6 = 0 on the fold)
    Pe, Po = plib.eo(Pt, U, m - 1)
    Re, Ro = plib.eo(b, U, m)
    F1 = Pe * Re + U * Po * Ro; F2 = Po * Re - Pe * Ro
    return dict(S=S, a=a, b=b, d=d, m=m, i=i, F1=F1, F2=F2, a6=a[m], d6=d[m], b6=b[m], a5=a[m - 1])
def dehom(f, S, fix):
    ctx = S['ctx']; names = S['hn'] + S['cn'] + ['u']; one = ctx.from_dict({(0,) * ctx.nvars(): 1})
    return f.compose(*[one if nm in fix else g for nm, g in zip(names, ctx.gens())])
if __name__ == '__main__':
    import sys
    net, X = sys.argv[1], sys.argv[2]
    Fd = fold(net, X); S = Fd['S']
    for k in ['F1', 'F2', 'a6', 'd6', 'a5']:
        f = dehom(Fd[k], S, {'c1', 'hMp'})
        print(k, len(Fd[k]), '->', len(f), 'neg', sum(1 for c in f.coeffs() if c < 0), 'deg', f.total_degree())
