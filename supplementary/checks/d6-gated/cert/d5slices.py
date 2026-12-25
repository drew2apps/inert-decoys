# Delta5(Q_t), Q_t = r + t*lam*D (X = M), in a shift chart (hMpp = hE + tau  or  hE = hMpp + sig), sliced by
# degree in the 'grading' variables G (t, a, b, u_i), which do not occur in D6s.  Exact (python-flint).
import json, sys, os, time, resource, itertools
import sympy as sp, flint
def mem(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1048576
def setup(NET, CHART):
    d = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), f'{NET}_M.json')))
    V0 = d['vars']; S0 = {n: sp.Symbol(n) for n in V0}
    rE = [sp.sympify(s) for s in d['r']]; DE = [sp.sympify(s) for s in d['D']]
    t = sp.Symbol('t'); tau = sp.Symbol('tau'); sig = sp.Symbol('sig')
    if CHART == 'T': sub = {S0['hMpp']: S0['hE'] + tau}; old, new = 'hMpp', 'tau'
    elif CHART == 'S': sub = {S0['hE']: S0['hMpp'] + sig}; old, new = 'hE', 'sig'
    else: raise SystemExit('chart T or S')
    H = [n for n in V0 if n.startswith('h') and n != old] + [new]
    G = ['t'] + [n for n in V0 if not n.startswith('h')]
    W = H + G
    _D6 = sp.factor(DE[6]); pre = sp.Mul(*[f**m for f, m in sp.factor_list(_D6)[1] if not any(str(s).startswith('h') for s in f.free_symbols)])
    D6s = sp.expand(sp.cancel(DE[6] / pre))
    q = [sp.expand((rE[i] + t * (DE[i + 1] if i + 1 <= 6 else 0)).subs(sub)) for i in range(7)]
    D6c = sp.expand(D6s.subs(sub))
    return dict(H=H, G=G, W=W, q=q, D6c=D6c, pre=pre, sub=sub, rE=rE, DE=DE, V0=V0)
qs = sp.symbols('q0:7')
def hurwitz_expansion(k=5):
    M = sp.Matrix(k, k, lambda i, j: qs[2*(j+1)-(i+1)] if 0 <= 2*(j+1)-(i+1) <= 6 else 0)
    return sp.Poly(sp.expand(M.det()), *qs).as_dict()
def to_flint(e, ctx, W):
    e = sp.expand(e)
    if e == 0: return ctx.from_dict({})
    return ctx.from_dict({tuple(int(x) for x in m): int(c) for m, c in sp.Poly(e, *sp.symbols(W)).as_dict().items()})
def graded_parts(P, nH, nG):
    # dict: G-exponent tuple -> {H-exponent tuple: coeff}
    out = {}
    for m, c in zip(P.monoms(), P.coeffs()):
        out.setdefault(tuple(m[nH:]), {})[tuple(m[:nH])] = int(c)
    return out
