"""Stoichiometric trace test for rank-2 networks: c_i(v) = sum_j N_ij y_ji v_j, so J_ii = h_i c_i(v).
If max of c_i over the flux polytope {v >= 0, N v = 0, sum v = 1} is <= 0 for every i (exact LP over rationals via
enumeration of the polytope's vertices), and trace < 0 in the interior, then p1 = -trace J > 0 at every positive
steady state for all rate constants. Rank 2 then gives regularity once some positive steady state is stable."""
import sympy as sp, itertools
def vertices(N):
    n, m = N.shape; A = N.col_join(sp.ones(1, m)); b = sp.zeros(n, 1).col_join(sp.Matrix([1]))
    r = A.rank(); out = []
    for S in itertools.combinations(range(m), r):
        As = A[:, list(S)]
        if As.rank() < r: continue
        sol = As.gauss_jordan_solve(b)[0] if As.rank() == r else None
        try:
            x, params = As.gauss_jordan_solve(b)
        except ValueError:
            continue
        if params.shape[0]: continue
        v = sp.zeros(m, 1)
        for t, j in enumerate(S): v[j] = x[t]
        if all(e >= 0 for e in v) and (A*v - b).is_zero_matrix: out.append(tuple(v))
    return sorted(set(out))
def test(name, Y, Yp):
    Y, Yp = sp.Matrix(Y).T, sp.Matrix(Yp).T; N = Yp - Y; n, m = N.shape
    V = vertices(N)
    C = [[sum(N[i, j]*Y[i, j]*v[j] for j in range(m)) for i in range(n)] for v in V]
    mx = [max(c[i] for c in C) for i in range(n)]
    print(name, '| rank', N.rank(), '| flux-polytope vertices', len(V), '| max c_i over vertices', mx,
          '| trace < 0 on every vertex:', all(sum(c) < 0 for c in C))
test('counterexample (Prop. 21)', [[2,0,0],[0,2,0],[1,1,0],[1,1,0],[0,0,1],[0,1,1]],
                                  [[1,0,1],[1,1,0],[2,0,0],[0,2,0],[0,1,0],[2,0,0]])
test('S2 (rank-2 switch)', [[1,1,0],[2,0,0],[0,2,0],[0,0,1],[0,0,2]], [[0,0,2],[1,1,0],[0,0,2],[1,0,0],[0,1,1]])
# Closed form for the counterexample: eliminate v1, v3 with N v = 0.
v = sp.symbols('v1:7', positive=True)
Y = sp.Matrix([[2,0,0],[0,2,0],[1,1,0],[1,1,0],[0,0,1],[0,1,1]]).T
N = sp.Matrix([[1,0,1],[1,1,0],[2,0,0],[0,2,0],[0,1,0],[2,0,0]]).T - Y
sol = sp.solve(list(N*sp.Matrix(v)), [v[0], v[2]], dict=True)[0]
c = [sp.expand(sum(N[i, j]*Y[i, j]*v[j] for j in range(6)).subs(sol)) for i in range(3)]
print('counterexample: c_i with v1, v3 eliminated =', c, '| consistency (rank 2 -> one more relation):', sol)
