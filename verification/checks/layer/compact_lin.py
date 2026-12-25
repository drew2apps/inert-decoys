"""Linear system of the segment identity.  Unknowns z = (V coefficients on Vmon, upper-triangular Gram entries block by block).
Equation (coefficientwise):  sum_z z * P_z = eta*|fb|^2,  P_V(m) = -sum_i d_i(m) f_i,  P_G(k,a,b) = -(2-[a==b]) mult_k basis_a basis_b."""
import flint, time
from compact_model import CTX, build, q
def unknowns(M):
    cols = [('V', m) for m in M['Vmon']]
    for k, (basis, mult) in enumerate(M['blocks']):
        n = len(basis)
        for a in range(n):
            for b in range(a, n): cols.append(('G', k, a, b))
    return cols
def column_polys(M, verbose=False):
    t0 = time.time(); X = M['X']; f = M['f']; one = M['one']; polys = []
    for m in M['Vmon']:
        mon = CTX.from_dict({m: 1}); polys.append(-sum((mon.derivative(i)*f[i] for i in range(6) if m[i] > 0), CTX.from_dict({})))
    cache = {}
    for k, (basis, mult) in enumerate(M['blocks']):
        n = len(basis); key = id(basis)
        if key not in cache:
            cache[key] = {(a, b): basis[a]*basis[b] for a in range(n) for b in range(a, n)}
        pr = cache[key]
        for a in range(n):
            for b in range(a, n): polys.append(-(1 if a == b else 2)*mult*pr[(a, b)])
    if verbose: print('column polynomials: %d in %.1fs' % (len(polys), time.time()-t0), flush=True)
    return polys
def rhs_poly(M, eta):
    acc = CTX.from_dict({})
    for fi in M['fb']: acc += fi*fi
    return acc*eta
def sparse_system(polys, rhs):
    """rows indexed by monomials; returns (monolist, rows: list of dict col->fmpq, b: list fmpq)"""
    idx = {}; rows = []
    def row(mon):
        if mon not in idx: idx[mon] = len(rows); rows.append({})
        return rows[idx[mon]]
    for j, P in enumerate(polys):
        for mon, cf in zip(P.monoms(), P.coeffs()): row(mon)[j] = cf
    b = [flint.fmpq(0)]*len(rows)
    for mon, cf in zip(rhs.monoms(), rhs.coeffs()):
        row(mon); b.extend([flint.fmpq(0)]*(len(rows)-len(b))); b[idx[mon]] = cf
    b.extend([flint.fmpq(0)]*(len(rows)-len(b)))
    mons = [None]*len(rows)
    for m, i in idx.items(): mons[i] = m
    return mons, rows, b
