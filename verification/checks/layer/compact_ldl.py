from fractions import Fraction as Fr
def ldl_pd(A):
    """exact LDL^T without pivoting of a symmetric rational matrix (lower triangle used); True iff every pivot > 0, i.e. positive definite."""
    n = len(A); L = [[Fr(A[i][j]) for j in range(i+1)] for i in range(n)]
    for k in range(n):
        p = L[k][k]
        if p <= 0: return False
        for i in range(k+1, n):
            if L[i][k] == 0: continue
            l = L[i][k]/p
            for j in range(k+1, i+1): L[i][j] -= l*L[j][k]
    return True
