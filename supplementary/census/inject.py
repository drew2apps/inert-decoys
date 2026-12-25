"""Injectivity test (Feliu-Wiuf 2013; Mueller et al. 2016): expand the determinant of
 M(x, v): rows sum_j N_ij Y_lj v_j (non-pivot i), W_al x_l (pivot rows)
( = det of the Jacobian-with-conservation-laws times prod x_l ) as a polynomial in the positive symbols x, v.
If it is not identically zero and all its coefficients have one sign, the steady-state map is injective on every
class for all rate constants: at most one positive steady state per class."""
from fractions import Fraction as Fr
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from sympy.polys.domains import ZZ


def det_polynomial(net):
    n, r = net.n, net.r
    W, piv = net.conservation()
    prow = {p: a for a, p in enumerate(piv)}
    from math import lcm
    from functools import reduce
    xs = sp.symbols(f'x0:{n}'); vs = sp.symbols(f'v0:{r}')
    used_x = sorted({l for a in range(len(W)) for l in range(n) if W[a][l] != 0})
    gens = [xs[l] for l in used_x] + list(vs)
    R = ZZ[tuple(gens)] if gens else ZZ
    rows = []
    for i in range(n):
        if i in prow:
            a = prow[i]; L = reduce(lcm, [c.denominator for c in W[a]], 1)
            rows.append([R.from_sympy(sp.Integer(int(W[a][l] * L)) * xs[l]) if W[a][l] != 0 else R.zero for l in range(n)])
        else:
            L = reduce(lcm, [net.Nm[i][j].denominator for j in range(r)], 1)
            row = []
            for l in range(n):
                e = sum((sp.Integer(int(net.Nm[i][j] * L)) * net.Y[l][j] * vs[j] for j in range(r)
                         if net.Nm[i][j] != 0 and net.Y[l][j]), sp.Integer(0))
                row.append(R.from_sympy(e) if e != 0 else R.zero)
            rows.append(row)
    M = DomainMatrix(rows, (n, n), R)
    return M.det(), R


def injectivity(net):
    """Returns dict(n_pos, n_neg): numbers of positive / negative coefficients of the determinant polynomial."""
    d, R = det_polynomial(net)
    try:
        coeffs = list(d.coeffs()) if hasattr(d, 'coeffs') else ([d] if d != 0 else [])
    except Exception:
        coeffs = [c for _, c in d.terms()]
    npos = sum(1 for c in coeffs if c > 0); nneg = sum(1 for c in coeffs if c < 0)
    return dict(n_pos=npos, n_neg=nneg)


def reduced_det_polynomial(net):
    """Injectivity after dividing each steady-state equation by the monomial gcd of its terms.

    f_i = sum_j N_ij k_j x^(y_j) has the same positive zeros as g_i = f_i / x^(m_i), m_i = componentwise minimum of
    the y_j with N_ij != 0. g = A' (kappa o x^B') with one column per nonzero entry (i, j) of N and independent
    kappa_ij > 0. By Mueller et al. 2016 (Thm 1.4) g_kappa is injective on every class for all kappa iff its Jacobian
    is injective on the stoichiometric subspace for all kappa and x, i.e. iff
        det [ W_al x_l (pivot rows) ;  sum_j N_ij (Y_lj - m_il) v_ij (non-pivot rows i) ]   (v_ij > 0 independent)
    never vanishes; one-signed coefficients suffice. Shared rate constants are a special case of independent ones,
    so the network then has at most one positive steady state per class."""
    n, r = net.n, net.r
    W, piv = net.conservation()
    prow = {p: a for a, p in enumerate(piv)}
    from math import lcm
    from functools import reduce
    xs = sp.symbols(f'x0:{n}')
    used_x = sorted({l for a in range(len(W)) for l in range(n) if W[a][l] != 0})
    vsym = {}
    for i in range(n):
        if i in prow:
            continue
        for j in range(r):
            if net.Nm[i][j] != 0:
                vsym[(i, j)] = sp.Symbol(f'v{i}_{j}')
    gens = [xs[l] for l in used_x] + list(vsym.values())
    R = ZZ[tuple(gens)] if gens else ZZ
    rows = []
    for i in range(n):
        if i in prow:
            a = prow[i]; L = reduce(lcm, [c.denominator for c in W[a]], 1)
            rows.append([R.from_sympy(sp.Integer(int(W[a][l] * L)) * xs[l]) if W[a][l] != 0 else R.zero for l in range(n)])
        else:
            js = [j for j in range(r) if net.Nm[i][j] != 0]
            L = reduce(lcm, [net.Nm[i][j].denominator for j in js], 1) if js else 1
            m = [min(net.Y[l][j] for j in js) if js else 0 for l in range(n)]
            row = []
            for l in range(n):
                e = sum((sp.Integer(int(net.Nm[i][j] * L)) * (net.Y[l][j] - m[l]) * vsym[(i, j)] for j in js
                         if net.Y[l][j] - m[l] != 0), sp.Integer(0))
                row.append(R.from_sympy(e) if e != 0 else R.zero)
            rows.append(row)
    M = DomainMatrix(rows, (n, n), R)
    return M.det(), R


def reduced_injectivity(net):
    d, R = reduced_det_polynomial(net)
    try:
        coeffs = list(d.coeffs()) if hasattr(d, 'coeffs') else ([d] if d != 0 else [])
    except Exception:
        coeffs = [c for _, c in d.terms()]
    return dict(n_pos=sum(1 for c in coeffs if c > 0), n_neg=sum(1 for c in coeffs if c < 0))
