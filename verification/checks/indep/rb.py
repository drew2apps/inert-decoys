"""Independent builder (written from the network description only; imports no package code, reads no pickle).

DFC_R / NINE_R: M+E <-> ME -> Mp+E ; Mp+E <-> MpE -> Mpp+E ; Mpp+F <-> MppF -> Mp+F ; Mp+F <-> MpF -> M+F.
Steady-state fluxes: net c0 through site-1 cycle (M->Mp->M), net c1 through site-2 cycle; back-fluxes of the four
unbinding steps c2 (ME->M+E), c3 (MpE->Mp+E), c4 (MppF->Mpp+F), c5 (MpF->Mp+F).  Forward binding fluxes are then
b1 = c0+c2 (M+E), b2 = c1+c3 (Mp+E), b3 = c1+c4 (Mpp+F), b4 = c0+c5 (Mp+F).
Mass action: dv_j/dx_s = v_j * (stoich of s in reactant of j) / x_s = v_j * h_s.  J = Gamma diag(v) Y^T diag(h).
char poly det(sI - J) = sum_k a_k s^(9-k); a_k = e_k(eigs of -J) = sum of k x k principal minors of -J.
Symbolic: memoised Laplace on principal minors (no Berkowitz).  Numeric: flint fmpq_mat.charpoly (independent algorithm).
"""
import flint
from fractions import Fraction as Fr
from functools import lru_cache

SP = ['M', 'Mp', 'Mpp', 'E', 'F', 'ME', 'MpE', 'MppF', 'MpF']
HV = ['hM', 'hMp', 'hMpp', 'hE', 'hF', 'hME', 'hMpE', 'hMppF', 'hMpF']
CV = ['c0', 'c1', 'c2', 'c3', 'c4', 'c5']


def rxns(c):
    c0, c1, c2, c3, c4, c5 = c
    # (reactants, products, flux)
    return [
        (['M', 'E'], ['ME'], c0 + c2), (['ME'], ['M', 'E'], c2), (['ME'], ['Mp', 'E'], c0),
        (['Mp', 'E'], ['MpE'], c1 + c3), (['MpE'], ['Mp', 'E'], c3), (['MpE'], ['Mpp', 'E'], c1),
        (['Mpp', 'F'], ['MppF'], c1 + c4), (['MppF'], ['Mpp', 'F'], c4), (['MppF'], ['Mp', 'F'], c1),
        (['Mp', 'F'], ['MpF'], c0 + c5), (['MpF'], ['Mp', 'F'], c5), (['MpF'], ['M', 'F'], c0)]


def jacobian(c, h, zero):
    n = len(SP); ix = {s: i for i, s in enumerate(SP)}
    J = [[zero for _ in range(n)] for _ in range(n)]
    for lhs, rhs, v in rxns(c):
        net = {}
        for s in lhs: net[s] = net.get(s, 0) - 1
        for s in rhs: net[s] = net.get(s, 0) + 1
        for s in lhs:                      # derivative wrt x_s
            col = ix[s]
            for t, k in net.items():
                if k: J[ix[t]][col] = J[ix[t]][col] + k * v * h[col]
    return J


def steady_check(c):
    """the fluxes must balance at every species (steady state)."""
    bal = {s: 0 for s in SP}
    for lhs, rhs, v in rxns(c):
        for s in lhs: bal[s] -= v
        for s in rhs: bal[s] += v
    return all(x == 0 for x in bal.values())


# ---------------- numeric
def charpoly_num(c, h9):
    J = jacobian([Fr(x) for x in c], [Fr(x) for x in h9], Fr(0))
    M = flint.fmpq_mat(9, 9, [flint.fmpq(x.numerator, x.denominator) for row in J for x in row])
    cp = M.charpoly().coeffs()[::-1]          # [1, a1, ..., a9]
    return [Fr(int(x.p), int(x.q)) for x in cp]


def rD_num(c, h8):
    p0 = charpoly_num(c, [0] + list(h8)); p1 = charpoly_num(c, [1] + list(h8)); p2 = charpoly_num(c, [2] + list(h8))
    for k in range(10): assert p2[k] - 2 * p1[k] + p0[k] == 0     # affine in hM
    assert all(p0[k] == 0 and p1[k] == 0 for k in (7, 8, 9))
    return p0[:7], [p1[k] - p0[k] for k in range(7)]


# ---------------- symbolic
def build_sym():
    ctx = flint.fmpz_mpoly_ctx.get(tuple(CV + HV), 'lex'); g = ctx.gens()
    c = list(g[:6]); h = list(g[6:]); zero = ctx.from_dict({})
    J = jacobian(c, h, zero); n = 9
    mJ = [[-J[i][j] for j in range(n)] for i in range(n)]

    @lru_cache(maxsize=None)
    def det(rows, cols):          # rows, cols: tuples, equal length
        if not rows: return ctx.from_dict({tuple([0] * 15): 1})
        r0 = rows[0]; rest = rows[1:]; acc = zero
        for k, cc in enumerate(cols):
            e = mJ[r0][cc]
            if e.is_zero(): continue
            sub = det(rest, cols[:k] + cols[k + 1:])
            if sub.is_zero(): continue
            acc = acc + e * sub if k % 2 == 0 else acc - e * sub
        return acc
    from itertools import combinations
    a = [ctx.from_dict({tuple([0] * 15): 1})]
    for k in range(1, 10):
        s = zero
        for S in combinations(range(n), k): s = s + det(S, S)
        a.append(s)
    det.cache_clear()
    assert all(a[k].is_zero() for k in (7, 8, 9))
    iM = 6
    r = []; D = []
    for k in range(7):
        assert a[k].degrees()[iM] <= 1 if not a[k].is_zero() else True
        d0 = {}; d1 = {}
        for m, co in a[k].to_dict().items():
            m = tuple(int(x) for x in m)
            if m[iM] == 0: d0[m] = int(co)
            else: mm = list(m); mm[iM] = 0; d1[tuple(mm)] = int(co)
        r.append(ctx.from_dict(d0)); D.append(ctx.from_dict(d1))
    return ctx, r, D
