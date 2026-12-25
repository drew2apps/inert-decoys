"""Second implementation (sympy, from the reaction lists) of the ONE / ONE_R sign patterns:
for each species X, with R = charpoly of the core Jacobian with x_X -> infinity (h_X = 0) and D = d charpoly/d h_X
(reduced by the conservation factor), K1 = Do*Re - De*Ro and G1 = Re*De + u*Ro*Do at l = i w (u = w^2).
'never fires' <=> zeta = D/R never in the open 2nd quadrant; sufficient: all coeffs of K1 < 0, or all of G1 > 0."""
import sympy as sp, itertools
NETS = {
 'ONE': (['S0', 'S1', 'E', 'F', 'C1', 'C2'], [('S0+E', 'C1'), ('C1', 'S1+E'), ('S1+F', 'C2'), ('C2', 'S0+F')]),
}
NETS['ONE_R'] = (NETS['ONE'][0], NETS['ONE'][1] + [('C1', 'S0+E'), ('C2', 'S1+F')])
for net, (spc, rx) in NETS.items():
    n = len(spc); ix = {s: i for i, s in enumerate(spc)}
    h = sp.symbols('h0:%d' % n, positive=True)
    k = sp.symbols('k0:%d' % len(rx), positive=True)
    # steady-state flux parametrisation: a flux vector in ker N with v>0 written via rate constants at x = 1/h:
    # use generic positive fluxes v_r (symbols) constrained to ker N: ONE has 1 cycle, ONE_R adds 2 reverse pairs.
    N = sp.zeros(n, len(rx)); Y = sp.zeros(n, len(rx))
    for j, (a, b) in enumerate(rx):
        for s in a.split('+'): N[ix[s], j] -= 1; Y[ix[s], j] += 1
        for s in b.split('+'): N[ix[s], j] += 1
    ker = N.nullspace()
    c = sp.symbols('c0:%d' % len(ker), positive=True)
    # extreme rays: for these nets the nullspace basis returned by sympy may have negative entries; use known cycles
    cyc = [[0, 1, 2, 3]] + ([[0, 4], [2, 5]] if net == 'ONE_R' else [])
    v = [0] * len(rx)
    for cj, mode in zip(c, cyc):
        for r in mode: v[r] += cj
    assert all(sp.simplify(e) == 0 for e in N * sp.Matrix(v))
    J = N * sp.diag(*v) * Y.T * sp.diag(*h)
    l, u = sp.symbols('l u')
    for X in spc:
        i = ix[X]
        p = sp.Poly(sp.expand((l * sp.eye(n) - J).det(method='berkowitz')), l)
        co = p.all_coeffs()
        while co[-1] == 0: co.pop()
        pr = co                      # high -> low, reduced
        b = [sp.expand(e.subs(h[i], 0)) for e in pr]
        d = [sp.expand(sp.diff(e, h[i])) for e in pr]
        m = len(pr) - 1
        def eo(a):
            Pe = sum(a[kk] * (-u) ** ((m - kk) // 2) for kk in range(len(a)) if (m - kk) % 2 == 0)
            Po = sum(a[kk] * (-u) ** ((m - kk - 1) // 2) for kk in range(len(a)) if (m - kk) % 2 == 1)
            return sp.expand(Pe), sp.expand(Po)
        Re, Ro = eo(b); De, Do = eo(d)
        K1 = sp.Poly(sp.expand(Do * Re - De * Ro), *h, *c, u)
        G1 = sp.Poly(sp.expand(Re * De + u * Ro * Do), *h, *c, u)
        kneg = all(cf < 0 for cf in K1.coeffs()); gpos = all(cf > 0 for cf in G1.coeffs())
        print(net, X, 'K1 terms', len(K1.coeffs()), 'all<0', kneg, '| G1 terms', len(G1.coeffs()), 'all>0', gpos, '=> never fires:', kneg or gpos)
