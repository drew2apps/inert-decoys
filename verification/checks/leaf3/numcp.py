# Independent numeric characteristic polynomial mod p (Hessenberg reduction), no flint.
import sys
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import net
def charpoly_modp(J, p):
    n = len(J); H = [row[:] for row in J]
    for m in range(1, n-1):          # reduce to upper Hessenberg by similarity
        piv = None
        for i in range(m, n):
            if H[i][m-1] % p: piv = i; break
        if piv is None: continue
        if piv != m:
            H[m], H[piv] = H[piv], H[m]
            for row in H: row[m], row[piv] = row[piv], row[m]
        inv = pow(H[m][m-1], p-2, p)
        for i in range(m+1, n):
            u = H[i][m-1]*inv % p
            if u:
                H[i] = [(a - u*b) % p for a, b in zip(H[i], H[m])]
                for row in H: row[m] = (row[m] + u*row[i]) % p
    # char poly of Hessenberg: P_k(t) recursion; poly as list low->high
    P = [[1]]
    for k in range(1, n+1):
        # P_k = (t - h_kk) P_{k-1} - sum_{i<k} h_{i,k} * prod_{j=i+1..k} h_{j,j-1} * P_{i-1}
        prev = P[k-1]
        new = [0] + prev[:]                      # t*P_{k-1}
        hkk = H[k-1][k-1]
        for i, c in enumerate(prev): new[i] = (new[i] - hkk*c) % p
        prod = 1
        for i in range(k-1, 0, -1):
            prod = prod*H[i][i-1] % p
            coef = H[i-1][k-1]*prod % p
            if coef:
                for j, c in enumerate(P[i-1]): new[j] = (new[j] - coef*c) % p
        P.append(new)
    return P[n]   # low->high, monic degree n
def jac_modp(c, h, p):
    N, Y = net.stoich(); n = 9; R = len(net.REACT)
    v = [sum(cv*c[ci] for ci, cv in fl.items()) % p for (_, _, fl) in net.REACT]
    return [[sum(N[i][r]*v[r]*Y[r][j] for r in range(R))*h[j] % p for j in range(n)] for i in range(n)]
def a_modp(c, h, p):
    cp = charpoly_modp(jac_modp(c, h, p), p)    # det(tI-J) = sum cp[i] t^i
    return {k: cp[9-k] % p for k in range(0, 10)}
