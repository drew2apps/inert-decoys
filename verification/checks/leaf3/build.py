# Own symbolic build: r_k, D_k for DFC_R with X = M, then the leaf-III polynomials.
import sys, itertools, time
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import flint, net
CN = ['c0','c1','c2','c3','c4','c5']
HN = ['h'+s for s in net.SPECIES]          # hM hMp hMpp hE hF hME hMpE hMppF hMpF
V15 = CN + HN
VN = ['c0','c1','c3','c4','c5','hMp','hMpp','hE','hF','hME','hMpE','hMppF','hMpF']
C15 = flint.fmpz_mpoly_ctx.get(tuple(V15), 'degrevlex')
C13 = flint.fmpz_mpoly_ctx.get(tuple(VN), 'degrevlex')
g15 = dict(zip(V15, C15.gens())); g13 = dict(zip(VN, C13.gens()))

def charpoly_sym():
    A = net.A_entries(); n = 9
    L = [[sum((cv*g15[CN[ci]] for ci, cv in A[i][j].items()), C15.from_dict({})) for j in range(n)] for i in range(n)]
    memo = {}
    def det(rows, cols):   # Laplace along first row; rows/cols tuples
        key = (rows, cols)
        if key in memo: return memo[key]
        if len(rows) == 1: return L[rows[0]][cols[0]]
        r0 = rows[0]; tot = C15.from_dict({}); sgn = 1
        for idx, c in enumerate(cols):
            e = L[r0][c]
            if not e.is_zero():
                sub = det(rows[1:], cols[:idx]+cols[idx+1:])
                tot = tot + sgn*e*sub if sgn > 0 else tot - e*sub
            sgn = -sgn
        memo[key] = tot; return tot
    a = [C15.from_dict({0: 1}) if False else None]*10
    a = [C15.from_dict({}) for _ in range(10)]
    for k in range(1, 10):
        for S in itertools.combinations(range(n), k):
            d = det(S, S)
            if d.is_zero(): continue
            hm = C15.from_dict({}) + 1
            for j in S: hm = hm*g15[HN[j]]
            a[k] = a[k] + d*hm
    return a   # a[k] = E_k(-J) = coefficient of lambda^(9-k) in det(lambda I - J)

def to13(p):
    """map a 15-var poly free of c2 and hM to the 13-var ring"""
    d = {}
    for mon, cf in zip(p.monoms(), p.coeffs()):
        assert mon[2] == 0 and mon[6] == 0
        m = (mon[0], mon[1], mon[3], mon[4], mon[5]) + tuple(mon[7:])
        d[m] = cf
    return C13.from_dict(d)

def build(verbose=True):
    t = time.time()
    a = charpoly_sym()
    for k in (7, 8, 9): assert a[k].is_zero(), k
    hM = 'hM'; c2 = 'c2'; c0 = g15['c0']; c2g = g15['c2']
    r, D = {}, {}
    for k in range(1, 7):
        dk = a[k].derivative(hM)
        assert dk.derivative(hM).is_zero()           # affine in hM
        r[k] = a[k] - g15['hM']*dk
        assert r[k].derivative(hM).is_zero()
        D[k] = dk
    # affinity of r_k in c2, divisibility of D_k by (c0+c2) with quotient free of c2
    R1, Dh = {}, {}
    for k in range(1, 6):
        q = r[k].derivative(c2)
        assert q.derivative(c2).is_zero(), ('r affine', k)
        R1[k] = to13(q)
        Q, Rm = divmod(D[k], c0 + c2g)
        assert Rm.is_zero() and Q.derivative(c2).is_zero(), ('Dhat', k)
        Dh[k] = to13(Q)
    assert Dh[1] == C13.from_dict({}) + 1
    if verbose:
        print('build', round(time.time()-t, 1), 's; terms r:', [len(r[k]) for k in r], 'D:', [len(D[k]) for k in D])
        print('R1:', [len(R1[k]) for k in R1], 'Dh:', [len(Dh[k]) for k in Dh])
    return a, r, D, R1, Dh

def leaf(R1, Dh):
    one = C13.from_dict({}) + 1
    # W1hat(x) = R1e(x)*Dho(x) - x*phat(x)*R1o(x), coefficients w[j] of x^j
    R1e = [R1[5], -R1[3], R1[1]]            # const, x, x^2
    Dho = [Dh[5], -Dh[3], Dh[1]]
    ph = [-Dh[4], Dh[2]]
    R1o = [R1[4], -R1[2]]
    w = [C13.from_dict({}) for _ in range(5)]
    for i, u in enumerate(R1e):
        for j, v in enumerate(Dho): w[i+j] += u*v
    for i, u in enumerate(ph):
        for j, v in enumerate(R1o): w[1+i+j] -= u*v
    return w

def Qh_from_w(w, Dh, ks=(0,1,2,3,4)):
    from math import comb
    D2, D4 = Dh[2], Dh[4]
    p2 = [C13.from_dict({})+1]; p4 = [C13.from_dict({})+1]
    for _ in range(4): p2.append(p2[-1]*D2); p4.append(p4[-1]*D4)
    Q = {}
    for k in ks:
        s = C13.from_dict({})
        for j in range(k, 5):
            s += comb(j, k)*w[j]*p4[j-k]*p2[4-j]
        Q[k] = s
    return Q

if __name__ == '__main__':
    a, r, D, R1, Dh = build()
