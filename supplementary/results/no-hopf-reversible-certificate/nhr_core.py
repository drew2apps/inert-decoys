"""NINE_R = Vassena's network (1.3), all 12 rates > 0.
Builds the 9x9 Jacobian in Vassena's 16 partial-derivative symbols p (his (5.1)), char poly by
fraction-free Bareiss (python-flint), then substitutes an own polynomial parametrization of the
steady-state set {(MA1),(MA2)} of NINE_R:
 u2 = R1 u3, v5 = R2 v6, x8 = R3 x9, y11 = R4 y12,
 e1 = b10 (1+R1) s, e4 = b4 (1+R4) s, f10 = b10 (1+R2) r, f7 = b4 (1+R3) r,
with all of a,b4,b10,c,s,r,u3,v6,x9,y12 > 0 and R1..R4 > 0 (R = 0 is NINE's face).
Writes nhr_c.pkl (c0..c6, P5, P6 in p and substituted). Run: python3 -I nhr_core.py"""
import flint, time, pickle
def build_c(verbose=True):
    names = ('a','b4','b10','c','e1','e4','f7','f10','u2','u3','v5','v6','x8','x9','y11','y12','lam')
    ctx = flint.fmpz_mpoly_ctx.get(names, 'lex')
    G = dict(zip(names, ctx.gens()))
    S = ['A','B','C','E','F','U','V','X','Y']
    RX = [(['A','E'],['U'],{'A':'a','E':'e1'}), (['U'],['A','E'],{'U':'u2'}), (['U'],['B','E'],{'U':'u3'}),
          (['B','E'],['V'],{'B':'b4','E':'e4'}), (['V'],['B','E'],{'V':'v5'}), (['V'],['C','E'],{'V':'v6'}),
          (['C','F'],['X'],{'C':'c','F':'f7'}), (['X'],['C','F'],{'X':'x8'}), (['X'],['B','F'],{'X':'x9'}),
          (['B','F'],['Y'],{'B':'b10','F':'f10'}), (['Y'],['B','F'],{'Y':'y11'}), (['Y'],['A','F'],{'Y':'y12'})]
    zero = ctx.from_dict({})
    J = [[zero for _ in S] for _ in S]
    for reac, prod, d in RX:
        st = {}
        for s in reac: st[s] = st.get(s, 0) - 1
        for s in prod: st[s] = st.get(s, 0) + 1
        for sp_, sym in d.items():
            j = S.index(sp_)
            for t, nu in st.items():
                J[S.index(t)][j] = J[S.index(t)][j] + nu * G[sym]
    lam = G['lam']
    M = [[(lam if i == j else zero) - J[i][j] for j in range(9)] for i in range(9)]
    t0 = time.time(); n = 9; prev = ctx.from_dict({(0,)*17: 1})
    for k in range(n - 1):
        piv = M[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                q, r = divmod(M[i][j]*piv - M[i][k]*M[k][j], prev); assert r.is_zero(); M[i][j] = q
        prev = piv
    det = M[n-1][n-1]
    coef = {}
    for mon, cf in zip(det.monoms(), det.coeffs()):
        coef.setdefault(mon[16], {})[mon[:16] + (0,)] = int(cf)
    assert set(coef) == set(range(3, 10))
    c = [coef[9 - k] for k in range(7)]
    P5 = {m: v for m, v in c[5].items() if v > 0}; P6 = {m: v for m, v in c[6].items() if v > 0}
    if verbose: print('char poly s', round(time.time()-t0, 1), ' terms c0..c6:', [len(x) for x in c],
          ' neg:', [sum(v < 0 for v in x.values()) for x in c], flush=True)
    # substituted ring
    nn = ('a','b4','b10','c','s','r','u3','v6','x9','y12','R1','R2','R3','R4')
    ctx2 = flint.fmpz_mpoly_ctx.get(nn, 'lex')
    g = dict(zip(nn, ctx2.gens())); one = ctx2.from_dict({(0,)*14: 1})
    sub = [g['a'], g['b4'], g['b10'], g['c'],
           g['b10']*(one+g['R1'])*g['s'], g['b4']*(one+g['R4'])*g['s'],
           g['b4']*(one+g['R3'])*g['r'], g['b10']*(one+g['R2'])*g['r'],
           g['R1']*g['u3'], g['u3'], g['R2']*g['v6'], g['v6'], g['R3']*g['x9'], g['x9'], g['R4']*g['y12'], g['y12'], one]
    def S_(D): return ctx.from_dict(D).compose(*sub, ctx=ctx2)
    cs = [S_(x) for x in c]; P5s = S_(P5); P6s = S_(P6)
    def info(P):
        cf = P.coeffs(); return len(cf), sum(1 for x in cf if x < 0)
    for k in range(7):
        if verbose: print(f'c{k} substituted: terms, neg =', info(cs[k]))
    if verbose: print('P5, P6 substituted:', info(P5s), info(P6s))
    return nn, ctx2, cs, P5s, P6s, c, P5, P6

if __name__ == '__main__':
    nn, ctx2, cs, P5s, P6s, c, P5, P6 = build_c()
    pickle.dump({'nn': nn, 'c': [dict(zip(P.monoms(), map(int, P.coeffs()))) for P in cs],
                 'P5': dict(zip(P5s.monoms(), map(int, P5s.coeffs()))), 'P6': dict(zip(P6s.monoms(), map(int, P6s.coeffs())))},
                open('nhr_c.pkl', 'wb'))
