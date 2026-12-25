"""check `sign-lemmas-and-witnesses` H1/H2: sign lemmas recomputed from check `sign-lemmas-and-witnesses`'s own principal-minor a5, a6 (check_poly), and the Lean certificate
literals (PME_*, PMppF_*, PA5_NINE) compared with them. Also Lemma A5 for NINE_R with the flux-weighted multiplier."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_poly import *
L = '../../results/sign-lemmas-and-witnesses/lean/'
def at0(p, i): return {m: c for m, c in p.items() if m[i] == 0}
def d(p, i):
    o = {}
    for m, c in p.items():
        if m[i]:
            mm = list(m); mm[i] -= 1; o[tuple(mm)] = o.get(tuple(mm), 0) + c * m[i]
    return o
def lin(V, names, const=0):
    o = {}
    for t in names:
        m = [0] * len(V)
        if t != '1': m[V.index(t)] = 1
        o[tuple(m)] = o.get(tuple(m), 0) + 1
    return o
neg = lambda p: sum(c < 0 for c in p.values())
ok = True
for net, sfx in (('NINE', 'NINE'), ('NINE_R', 'NINER')):
    V, a = charcoeffs(net, (5, 6)); a5, a6 = a[5], a[6]; h = lambda s: V.index('h' + s)
    for X in ('MpE', 'MpF', 'ME', 'MppF', 'M', 'Mp', 'Mpp', 'E', 'F'):
        c = at0(a6, h(X)); print(net, 'a6|h_%s=0: %d terms, %d negative' % (X, len(c), neg(c)))
    for X, q in (('ME', ['hM', 'hE']), ('MppF', ['hMpp', 'hF'])):
        assert max(m[h(X)] for m in a6) <= 1
        P = P_add(P_mul(lin(V, q), d(a6, h(X))), at0(a6, h(X)), -1)
        lit = lean_literal(L + 'NineCerts.lean', 'P%s_%s' % (X, sfx))
        print(net, 'ident_%s: %d terms, %d negative; Lean literal equal: %s' % (X, len(P), neg(P), lit == P)); ok &= lit == P and neg(P) == 0
    negm = [m for m, c in a6.items() if c < 0]
    print(net, 'a6 negatives', len(negm), 'all contain hMpE*hMpF:', all(m[h('MpE')] and m[h('MpF')] for m in negm))
    c1 = lin(V, ['hM', 'hE', 'hME']); c3 = lin(V, ['hMpp', 'hF', 'hMppF'])
    if net == 'NINE':
        w1, w3 = lin(V, ['1']), lin(V, ['f'])
    else:
        w1, w3 = lin(V, ['1', 'r1']), lin(V, ['f', 'r3'])   # flux weights v(M+E->ME), v(Mpp+F->MppF)
    C1, C3 = P_mul(w1, c1), P_mul(w3, c3)
    P = P_add(P_mul(P_mul(C1, C3), a5), P_mul(a6, P_add(C1, C3)), -1)
    print(net, 'A5 (flux-weighted multiplier): %d terms, %d negative' % (len(P), neg(P)))
    if net == 'NINE':
        lit = lean_literal(L + 'NineCerts.lean', 'PA5_NINE'); print(' PA5_NINE literal equal:', lit == P); ok &= lit == P
    else:
        f = lin(V, ['f']); Pn = P_add(P_mul(P_mul(P_mul(f, c1), c3), a5), P_mul(a6, P_add(c1, P_mul(f, c3))), -1)
        print(net, 'A5 with the NINE multiplier f c1 c3: %d terms, %d negative' % (len(Pn), neg(Pn)))
print('ALL OK' if ok else 'FAIL')
