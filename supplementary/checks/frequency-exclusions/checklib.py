"""check `frequency-exclusions` independent build (sympy only; no import of study code).
Mass action at a positive steady state, convex coordinates: rate_r = v_r, h_s = 1/x_s,
J[i][j] = sum_r Nstoich[i][r] * v_r * Yreact[j][r] * h_j. char poly det(l I - J) = sum_k a_k l^(n-k),
a_k = (-1)^k * (sum of k x k principal minors of J) = (-1)^k sum_S det(Mv[S,S]) prod_{s in S} h_s.
Fluxes v from the extreme rays of ker N (cycles; reversible pairs) entered by hand below, re-derived and checked
(N v = 0) at import."""
import itertools, sympy as sp

SPEC = ['M', 'Mp', 'Mpp', 'E', 'F', 'ME', 'MpE', 'MppF', 'MpF']
# distributive two-site phosphorylation/dephosphorylation, typed by check `frequency-exclusions`
RX9 = [('M E', 'ME'), ('ME', 'Mp E'), ('Mp E', 'MpE'), ('MpE', 'Mpp E'),
       ('Mpp F', 'MppF'), ('MppF', 'Mp F'), ('Mp F', 'MpF'), ('MpF', 'M F')]
RXR = RX9 + [('ME', 'M E'), ('MpE', 'Mp E'), ('MppF', 'Mpp F'), ('MpF', 'Mp F')]

H = sp.symbols('h_' + ' h_'.join(SPEC), positive=True)
HD = dict(zip(SPEC, H))
C = sp.symbols('c1:7', positive=True)


def net(name):
    rx = RX9 if name == 'NINE' else RXR
    c = C[:2] if name == 'NINE' else C[:6]
    # fluxes: kinase cycle M->ME->Mp->MpF->M uses reactions 0,1,6,7 (flux c1);
    # Mp->MpE->Mpp->MppF->Mp uses 2,3,4,5 (flux c2); NINE_R: futile binding pairs 0/8 (c3), 2/9 (c4),
    # 4/10 (c5), 6/11 (c6)
    v = [0] * len(rx)
    for r in (0, 1, 6, 7): v[r] += c[0]
    for r in (2, 3, 4, 5): v[r] += c[1]
    if name == 'NINE_R':
        for k, (r, s) in enumerate([(0, 8), (2, 9), (4, 10), (6, 11)]):
            v[r] += c[2 + k]; v[s] += c[2 + k]
    n = len(SPEC); N = sp.zeros(n, len(rx)); Y = sp.zeros(n, len(rx))
    for j, (a, b) in enumerate(rx):
        for s in a.split(): N[SPEC.index(s), j] -= 1; Y[SPEC.index(s), j] += 1
        for s in b.split(): N[SPEC.index(s), j] += 1
    assert all(sp.expand(x) == 0 for x in N * sp.Matrix(v)), 'fluxes not steady'
    Mv = N * sp.diag(*v) * Y.T          # J = Mv diag(h)
    return dict(rx=rx, v=v, c=c, N=N, Y=Y, Mv=Mv)


def coeffs(name):
    from sympy.polys.matrices import DomainMatrix as DM
    G = net(name); Mv = G['Mv']; n = len(SPEC); a = [sp.Integer(1)]
    R = sp.ZZ[tuple(G['c'])]
    Mv = Mv.applyfunc(sp.expand)
    for k in range(1, n + 1):
        E = 0
        for S in itertools.combinations(range(n), k):
            sub = Mv.extract(list(S), list(S))
            if any(all(sub[i, j] == 0 for j in range(k)) for i in range(k)): continue
            d = DM.from_list([[sub[i, j] for j in range(k)] for i in range(k)], R).det()
            d = R.to_sympy(d)
            if d != 0: E += d * sp.Mul(*[H[i] for i in S])
        a.append(sp.expand((-1) ** k * E))
    while a[-1] == 0: a.pop()
    return G, a


def bd(a, X):
    hX = HD[X]
    b = [sp.expand(x.subs(hX, 0)) for x in a]
    d = [sp.expand(sp.diff(x, hX)) for x in a]
    for x, y, z in zip(a, b, d): assert sp.expand(y + hX * z - x) == 0   # a_k affine in h_X
    return b, d
