"""Shared: build T (Vassena (4.10)) on NINE_R's steady-state set as a flint fmpz_mpoly."""
import flint, pickle
def build_T(path='nhr_c.pkl'):
    d = pickle.load(open(path, 'rb')); nn = d['nn']
    ctx = flint.fmpz_mpoly_ctx.get(nn, 'lex')
    L = lambda D: ctx.from_dict(D)
    c = [L(x) for x in d['c']]; P5 = L(d['P5']); P6 = L(d['P6'])
    c0, c1, c2, c3, c4, c5, c6 = c
    N5 = P5 - c5
    D2 = c1*c2 - c3
    D3 = c3*D2 - c1**2*c4 + c1*c5
    D4 = c4*(D3 - c1*c5) - c5*(c2*D2 - 2*c1*c4) - c5**2 + c1*c6*D2
    B1 = c3*D3 - c1*c5*D2 + c1**3*c6
    B2 = P5*(c2*D2 - 2*c1*c4 + P5 + c5) - c1*P6*(c1*c2 - 2*c3)
    del D2, D3
    X = P5*D4; del D4
    X -= P6*B1; del B1
    X -= N5*B2
    return nn, ctx, X
