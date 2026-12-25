def berkowitz(A):
    """division-free charpoly det(l I - A), coefficients high -> low (Python mirror of the Lean code)."""
    n = len(A)
    p = [1]
    for r in range(1, n + 1):
        M = [row[:r - 1] for row in A[:r - 1]]
        c = [A[i][r - 1] for i in range(r - 1)]
        rho = A[r - 1][:r - 1]
        arr = A[r - 1][r - 1]
        T = [1, -arr]
        v = c
        for _ in range(r - 1):
            T.append(-sum(x * y for x, y in zip(rho, v)))
            v = [sum(M[i][j] * v[j] for j in range(r - 1)) for i in range(r - 1)]
        # p_r = Toeplitz(T) (r+1 x r) * p_{r-1}
        p = [sum(T[i - j] * p[j] for j in range(len(p)) if 0 <= i - j < len(T)) for i in range(r + 1)]
    return p
if __name__ == '__main__':
    import random, flint
    for t in range(20):
        n = random.randint(1, 7)
        A = [[random.randint(-9, 9) for _ in range(n)] for _ in range(n)]
        ref = [int(c) for c in flint.fmpz_mat(A).charpoly().coeffs()][::-1]
        assert berkowitz(A) == ref, (A, berkowitz(A), ref)
    print('berkowitz ok')
