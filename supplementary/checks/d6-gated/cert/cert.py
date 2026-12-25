# Gated LP certificate for one slice:  L*P = s0 + s1*g  with L, s0, s1 having nonnegative coefficients
# (P, g polynomials in the same variables; dicts exponent-tuple -> int). Float LP (HiGHS, simplex) then exact
# vertex recovery from the simplex basis (square system, float solve + rational reconstruction, exact check;
# fallback exact flint solve). Returns exact rational L and s1; the caller re-verifies.
import os, numpy as np, highspy, time, math, itertools
from fractions import Fraction as Fr
from scipy.sparse import csc_matrix
import scipy.sparse.linalg as spla
import flint
INF = highspy.kHighsInf
def add(a, b): return tuple(x + y for x, y in zip(a, b))
def sub(a, b): return tuple(x - y for x, y in zip(a, b))
def mul_dict(A, B):
    out = {}
    for a, ca in A.items():
        for b, cb in B.items():
            k = add(a, b); out[k] = out.get(k, 0) + ca * cb
    return {k: v for k, v in out.items() if v != 0}
def _enc(E, rad):
    k = np.zeros(E.shape[0], dtype=np.int64)
    for i in range(E.shape[1]): k = k * rad[i] + E[:, i]
    return k
def columns(Q, g):
    # all m >= 0 with m + gamma inside the degree box of Q for every gamma in supp(g), and m + gamma in supp(Q) for some gamma
    E = np.array(list(Q), dtype=np.int64); Gx = np.array(list(g), dtype=np.int64); n = E.shape[1]
    lim = E.max(0) - Gx.max(0)
    out = []
    for ga in Gx:
        D = E - ga
        ok = (D >= 0).all(1) & (D <= lim).all(1)
        out.append(D[ok])
    D = np.concatenate(out)
    if len(D) == 0: return []
    rad = D.max(0) + 1; k = np.unique(_enc(D, rad))
    R = np.zeros((len(k), n), dtype=np.int64)
    for i in range(n - 1, -1, -1): R[:, i] = k % rad[i]; k = k // rad[i]
    return [tuple(int(x) for x in r) for r in R]
def lp_matrix(Q, g, M1, Lsup=None, P=None):
    # rows mu: sum_m x_m g_{mu-m} - sum_l y_l P_{mu-l} <= Q_mu   (Q = 0 when L variable)
    E = np.array(list(Q), dtype=np.int64); n = E.shape[1]
    Gx = np.array(list(g), dtype=np.int64); Gc = np.array([g[k] for k in g], dtype=float)
    M = np.array(M1, dtype=np.int64).reshape(-1, n)
    blocks_k, blocks_c, blocks_v = [], [], []
    for gi, ga in enumerate(Gx):
        blocks_k.append(M + ga); blocks_c.append(np.arange(len(M1))); blocks_v.append(np.full(len(M1), Gc[gi]))
    nL = 0
    if Lsup:
        Pe = np.array(list(P), dtype=np.int64); Pc = np.array([float(P[k]) for k in P])
        for jl, l in enumerate(Lsup):
            blocks_k.append(Pe + np.array(l, dtype=np.int64)); blocks_c.append(np.full(len(Pe), len(M1) + jl)); blocks_v.append(-Pc)
        nL = len(Lsup)
    K = np.concatenate([E] + blocks_k)
    rad = K.max(0) + 1
    keys = _enc(K, rad)
    uq, inv = np.unique(keys, return_inverse=True)
    nr = len(uq); nc = len(M1) + nL
    rows = inv[len(E):]; cols = np.concatenate(blocks_c); vals = np.concatenate(blocks_v)
    A = csc_matrix((vals, (rows, cols)), shape=(nr, nc))
    b = np.zeros(nr); qv = np.array([float(Q[k]) for k in Q]); b[inv[:len(E)]] = qv
    return A, b, None
def solve_lp(A, b, extra_eq=None, cost=None):
    nr, nc = A.shape
    h = highspy.Highs(); h.setOptionValue('output_flag', False)
    if os.environ.get('HIGHS_TL'): h.setOptionValue('time_limit', float(os.environ['HIGHS_TL']))
    h.setOptionValue('solver', SOLVER if A.shape[0] > 20000 else 'simplex')
    if SOLVER == 'ipm': h.setOptionValue('run_crossover', 'on')
    L = highspy.HighsLp(); L.num_col_ = nc
    lo = np.full(nr, -INF); up = b.copy()
    if extra_eq is not None:   # one extra equality row (normalisation of L): coefficients on given columns
        jj, val = extra_eq
        from scipy.sparse import vstack, csr_matrix
        row = csr_matrix((np.ones(len(jj)), (np.zeros(len(jj), int), jj)), shape=(1, nc))
        A = vstack([A.tocsr(), row]).tocsc(); lo = np.append(lo, val); up = np.append(up, val); nr += 1
    L.num_row_ = nr
    L.col_cost_ = np.zeros(nc) if cost is None else cost
    L.col_lower_ = np.zeros(nc); L.col_upper_ = np.full(nc, INF)
    L.row_lower_ = lo; L.row_upper_ = up
    A = A.tocsc(); L.a_matrix_.format_ = highspy.MatrixFormat.kColwise
    L.a_matrix_.start_ = A.indptr; L.a_matrix_.index_ = A.indices; L.a_matrix_.value_ = A.data
    h.passModel(L); h.run()
    h._A = A; h._up = up
    return h
def exact_vertex(h, A, b, stats=None):
    # basic columns solve the square system on nonbasic (tight) rows; exact solution by iterative refinement with
    # exact residuals (Fractions) on a sparse float LU, then rational reconstruction, then an exact check.
    bs = h.getBasis(); K = highspy.HighsBasisStatus.kBasic
    bc = [j for j, s in enumerate(bs.col_status) if s == K]
    nbr = [i for i, s in enumerate(bs.row_status) if s != K]
    assert len(bc) == len(nbr), (len(bc), len(nbr))
    if not bc: return {}
    Asq = A.tocsr()[nbr, :].tocsc()[:, bc]; n = len(bc)
    rhs = [int(v) for v in b[nbr]]
    Ai = Asq.tocsr(); ind, ptr = Ai.indices, Ai.indptr; dat = [int(v) for v in Ai.data]
    lu = spla.splu(Asq.tocsc())
    xs = [Fr(0)] * n
    def resid(x):
        out = []
        for r_ in range(n):
            s_ = rhs[r_]
            for k in range(ptr[r_], ptr[r_ + 1]): s_ -= dat[k] * x[ind[k]]
            out.append(s_)
        return out
    def recon(x, bound):
        return [v.limit_denominator(bound) for v in x]
    for it in range(40):
        res = resid(xs)
        if all(v == 0 for v in res):
            if stats is not None: stats['refine_it'] = it; stats['n'] = n
            return {bc[k]: xs[k] for k in range(n) if xs[k] != 0}
        if stats is not None and stats.get('debug'): print('it', it, 'max|res|', float(max(abs(v) for v in res)), flush=True)
        mx = max(abs(v) for v in res); e2 = (Fr(mx).numerator.bit_length() - Fr(mx).denominator.bit_length()) if mx else 0
        sc = Fr(2) ** (-e2)                                 # exact power of two, so huge residuals do not overflow a float
        dx = lu.solve(np.array([float(Fr(v) * sc) for v in res]))
        xs = [x_ + Fr(float(d)) / sc for x_, d in zip(xs, dx)]
        if it >= 1:
            # digits of accuracy ~ 14*it; reconstruct a common denominator from a few entries, then round
            bound = 10 ** max(6, 7 * it)
            Dn = 1
            for k in range(n):
                if xs[k] == 0: continue
                v = (xs[k] * Dn)
                if abs(v - round(v)) < Fr(1, 10 ** 6): continue
                Dn = Dn * v.limit_denominator(bound).denominator
                if Dn > bound: break
            if Dn <= bound:
                xr = [Fr(round(v * Dn), Dn) for v in xs]
                if all(v == 0 for v in resid(xr)):
                    if stats is not None: stats['refine_it'] = it; stats['n'] = n; stats['den_digits'] = len(str(Dn))
                    return {bc[k]: xr[k] for k in range(n) if xr[k] != 0}
    raise RuntimeError('exact recovery failed (n=%d)' % n)
def check(P, g, L, s1, ctx):
    # exact: D*(L*P - s1*g) has nonnegative coefficients; returns (ok, #terms of s0, D)
    D = 1
    for v in list(L.values()) + list(s1.values()): D = D * v.denominator // math.gcd(D, v.denominator)
    Pf = ctx.from_dict({k: int(v) for k, v in P.items()}); gf = ctx.from_dict({k: int(v) for k, v in g.items()})
    Lf = ctx.from_dict({k: int(v * D) for k, v in L.items()}); Sf = ctx.from_dict({k: int(v * D) for k, v in s1.items()}) if s1 else ctx.from_dict({})
    if any(v < 0 for v in list(L.values()) + list(s1.values())): return False, 0, D
    S0 = Lf * Pf - Sf * gf
    return all(c >= 0 for c in S0.coeffs()) and not (Lf * Pf).is_zero(), len(S0), D
MAXROWS = 6_000_000
SOLVER = 'ipm'          # HiGHS IPM + crossover (a basis is needed for the exact recovery) on larger LPs
LTRIES = [(2, 'R'), (2, None), (3, 'R')]     # 'R': restricted multiplier variables (set by the caller via LVARS_R)
LVARS_R = None
def certify(P, g, ctx, Ldegs=(1, 2, 3), Lvars=None, log=None):
    t0 = time.time(); n = len(next(iter(P)))
    zero = tuple([0] * n)
    if min(P.values()) >= 0:
        return dict(L={zero: Fr(1)}, s1={}, how='positive', t=0.0)
    M1 = columns(P, g); A, b, idx = lp_matrix(P, g, M1)
    h = solve_lp(A, b); st = str(h.getModelStatus())
    if st.endswith('Optimal'):
        try: xs = exact_vertex(h, A, b)
        except RuntimeError: xs = None
        s1 = {M1[j]: v for j, v in xs.items()} if xs is not None else {}
        ok = check(P, g, {zero: Fr(1)}, s1, ctx)[0] if xs is not None else False
        if ok: return dict(L={zero: Fr(1)}, s1=s1, how='L=1', t=time.time() - t0, ncol=len(M1), nrow=A.shape[0])
    # multiplier attempts (a degree-2 L contains every degree-1 certificate times a variable, so degree 1 is skipped)
    for dL, Lv in LTRIES:
        if dL not in Ldegs: continue
        Lv = (LVARS_R if Lv == 'R' else Lv)
        if Lv == 'SKIP': continue
        Lvars_ = None if Lv is None else list(Lv)
        Lsup = [m for m in itertools.product(range(dL + 1), repeat=n) if sum(m) == dL and (Lvars_ is None or all(m[i] == 0 for i in range(n) if i not in Lvars_))]
        if len(P) * len(Lsup) > MAXROWS: continue
        LP_ = {}
        for l in Lsup:
            for mu in P: LP_[add(l, mu)] = 0
        M1 = columns(LP_, g); A, b, idx = lp_matrix(LP_, g, M1, Lsup, P)
        h = solve_lp(A, b, extra_eq=(np.arange(len(M1), len(M1) + len(Lsup)), 1.0))
        if not str(h.getModelStatus()).endswith('Optimal'): continue
        try: xs = exact_vertex(h, h._A, h._up)          # exact vertex of the joint (L, s1) LP
        except RuntimeError: continue
        Lq = {Lsup[j - len(M1)]: v for j, v in xs.items() if j >= len(M1)}
        s1 = {M1[j]: v for j, v in xs.items() if j < len(M1)}
        ok, _, _ = check(P, g, Lq, s1, ctx)
        if ok: return dict(L=Lq, s1=s1, how=f'L deg {dL}', t=time.time() - t0, ncol=len(M1), nrow=A.shape[0])
    return dict(L=None, s1=None, how='FAILED', t=time.time() - t0)
