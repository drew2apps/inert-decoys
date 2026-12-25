"""check `markevich-no-hopf`: exact symbolic Hurwitz determinants of the class Jacobian of BIOMD0000000026 over ALL positive steady states.
Free positive coordinates (m, e, f): M = m f^2, MAPKK = e, MKP3 = f. Every positive steady state is x(m,e,f), a
polynomial map with positive coefficients (bijection R_+^3 -> positive steady states; see NOTES.md).
Prints, for each Hurwitz determinant H_1..H_8 of det(lambda I - J_class), the number of terms and of negative
coefficients. If H_1..H_7 have only positive coefficients, every positive steady state has at most one eigenvalue
in the closed right half-plane, so no unstable focus / Hopf exists for any totals.
usage: python3 -I symb.py [name=value ...] (override SBML constants, exact decimal strings)"""
import sys, os, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import flint
from rmodel import SP, RX, KNAMES, Y, N, ELIM, KEEP, C, SBML
import xml.etree.ElementTree as ET

def exact_params(over):
    t = ET.parse(SBML).getroot(); ns = t.tag.split('}')[0] + '}'
    d = {p.attrib['id']: Fr(p.attrib['value']) for p in t.iter(ns + 'parameter')}
    for k, v in over.items(): d[k] = Fr(v)
    return d

def run(over, verbose=True, symbolic=()):
    d = exact_params(over)
    ctx = flint.fmpq_mpoly_ctx.get(('m', 'e', 'f') + tuple(symbolic), 'degrevlex')
    gens = ctx.gens(); m, e, f = gens[:3]
    q = lambda r: flint.fmpq(r.numerator, r.denominator)
    D = {k: q(v) for k, v in d.items()}
    for i, nm in enumerate(symbolic): D[nm] = gens[3 + i]
    M = m * f * f; E = e; F = f
    ME = D['k1'] * M * E / q(d['k_1'] + d['k2'])
    MpF = D['k2'] * ME / D['h5']
    # Mp = MpF*(h_4+h5)/(h4*F): MpF has factor f^2 so division by f is exact
    Mp = (MpF * q((d['h_4'] + d['h5']) / d['h4'])) / f
    MpE = D['k3'] * Mp * E / q(d['k_3'] + d['k4'])
    MppF = D['k4'] * MpE / D['h2']
    Mpp = (MppF * q((d['h_1'] + d['h2']) / d['h1'])) / f
    Xd = (D['h2'] * MppF + D['h_3'] * Mp * F) / D['h3']
    MF = (D['h5'] * MpF + D['h_6'] * M * F) / D['h6']
    v = dict(M=M, Mp=Mp, Mpp=Mpp, MAPKK=E, MKP3=F, M_MAPKK=ME, Mp_MAPKK=MpE, Mpp_MKP3=MppF,
             Mp_MKP3_dep=Xd, Mp_MKP3=MpF, M_MKP3=MF)
    x = [v[s] for s in SP]
    k = [D[n] for n in KNAMES]
    # exact steady-state check
    for i in range(len(SP)):
        acc = ctx.from_dict({})
        for j in range(len(RX)):
            if N[i, j] == 0: continue
            r = k[j]
            for s in range(len(SP)):
                if Y[j, s]: r = r * x[s]
            acc = acc + int(N[i, j]) * r
        assert acc == 0, ('not steady', SP[i])
    n = len(SP); zero = ctx.from_dict({})
    Jf = [[zero for _ in range(n)] for _ in range(n)]
    for j in range(len(RX)):
        reac = [s for s in range(n) if Y[j, s]]
        for s in reac:
            dv = k[j]
            for o in reac:
                if o != s: dv = dv * x[o]
            for i in range(n):
                if N[i, j]: Jf[i][s] = Jf[i][s] + int(N[i, j]) * dv
    A = [[Jf[a][b] - sum((Jf[a][ELIM[c]] * int(C[c, kb]) for c in range(3)), zero) for kb, b in enumerate(KEEP)] for a in KEEP]
    # Berkowitz: char poly of A, det(lambda I - A) = sum p[i] lambda^(n-i)
    nn = len(A)
    def berk(A):
        p = [ctx.from_dict({(0,)*ctx.nvars(): 1}), -A[0][0]]
        for r in range(1, len(A)):
            # A_r = [[A11 (r x r), col], [row, a]] build Toeplitz column
            Rw = A[r][:r]; Cl = [A[i][r] for i in range(r)]; a = A[r][r]; Ar = [row[:r] for row in A[:r]]
            col = [ctx.from_dict({(0,)*ctx.nvars(): 1}), -a]
            vec = Cl
            for t in range(r):
                val = sum((Rw[i] * vec[i] for i in range(r)), zero)
                col.append(-val)
                vec = [sum((Ar[i][jj] * vec[jj] for jj in range(r)), zero) for i in range(r)]
            # new p = Toeplitz(col) * p
            newp = []
            for i in range(r + 2):
                s = zero
                for jj in range(len(p)):
                    if 0 <= i - jj < len(col): s = s + col[i - jj] * p[jj]
                newp.append(s)
            p = newp
        return p
    t0 = time.time(); a = berk(A)
    assert len(a) == nn + 1
    if verbose: print('charpoly done %.1fs' % (time.time() - t0), [len(c) for c in a], flush=True)
    # Hurwitz matrix
    def H(kk):
        Mx = [[(a[2 * (j + 1) - (i + 1)] if 0 <= 2 * (j + 1) - (i + 1) <= nn else zero) for j in range(kk)] for i in range(kk)]
        # Bareiss fraction-free elimination (exact division); pivots assumed nonzero polynomials
        Mx = [row[:] for row in Mx]; prev = ctx.from_dict({(0,)*ctx.nvars(): 1}); sign = 1
        for c in range(kk - 1):
            if Mx[c][c] == 0:
                sw = next((r for r in range(c + 1, kk) if Mx[r][c] != 0), None)
                if sw is None: return zero
                Mx[c], Mx[sw] = Mx[sw], Mx[c]; sign = -sign
            for i in range(c + 1, kk):
                for j in range(c + 1, kk):
                    Mx[i][j] = (Mx[i][j] * Mx[c][c] - Mx[i][c] * Mx[c][j]) / prev
            prev = Mx[c][c]
        return sign * Mx[kk - 1][kk - 1]
    out = dict(params={kk: str(v) for kk, v in over.items()}, coeff_terms=[len(c) for c in a],
               coeff_neg=[sum(1 for _, cf in c.terms() if cf < 0) for c in a], H=[])
    for kk in range(1, (nn + 1) if os.environ.get("R23_H8") else nn):
        t0 = time.time(); h = H(kk)
        neg = sum(1 for _, cf in h.terms() if cf < 0)
        out['H'].append(dict(k=kk, terms=len(h), neg=neg, deg=int(h.total_degree()) if len(h) else None))
        if verbose: print('H%d terms %d neg %d deg %s (%.1fs)' % (kk, len(h), neg, out['H'][-1]['deg'], time.time() - t0), flush=True)
    return out, a

if __name__ == '__main__':
    over = dict(a.split('=') for a in sys.argv[1:] if not a.startswith('sym:'))
    sym = tuple(a[4:] for a in sys.argv[1:] if a.startswith('sym:'))
    out, _ = run(over, symbolic=sym)
    print(json.dumps({k: v for k, v in out.items() if k != 'params'}))
