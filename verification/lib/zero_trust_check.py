#!/usr/bin/env python3
"""Standalone checker for chart-positivity certificates. Plain Python 3, standard library only (no flint, no sympy).
usage: python3 -I check_cert.py SPEC.json IMAGE.txt [POINTS]
Checks (1) IMAGE has no negative coefficient and is not zero, and
(2) the identity  lhs(t) * IMAGE(t) == prod_k den_k^d_k * TARGET(phi(t))  at POINTS random integer points,
where TARGET (N2 or Delta5_r) is recomputed here from the reaction network, NOT read from a file.
(2) is Schwartz-Zippel: points are drawn by this program (os.urandom) uniformly from {1..2^64}^n; a false identity
passes one point with probability <= DEG/2^64, DEG printed below (a sound bound tracked through every operation)."""
import sys, json, os, hashlib, random, time
from fractions import Fraction as Fr
# ---- the network (dual futile cycle, irreversible), convex coordinates: J = N diag(v(c)) Y^T diag(h)
SP = ['M', 'Mp', 'Mpp', 'E', 'F', 'ME', 'MpE', 'MppF', 'MpF']
RX = [('M+E', 'ME'), ('ME', 'Mp+E'), ('Mp+E', 'MpE'), ('MpE', 'Mpp+E'),
      ('Mpp+F', 'MppF'), ('MppF', 'Mp+F'), ('Mp+F', 'MpF'), ('MpF', 'M+F')]
CYC = [[0, 1, 6, 7], [2, 3, 4, 5]]            # flux modes; v = c0*mode0 + c1*mode1
class R:  # rational value + sound bounds (dn, dd) on numerator / denominator degree as functions of chart variables
    __slots__ = ('v', 'dn', 'dd')
    def __init__(s, v, dn=0, dd=0): s.v, s.dn, s.dd = Fr(v), dn, dd
    def __add__(a, b): b = b if isinstance(b, R) else R(b); return R(a.v + b.v, max(a.dn + b.dd, b.dn + a.dd), a.dd + b.dd)
    __radd__ = __add__
    def __neg__(a): return R(-a.v, a.dn, a.dd)
    def __sub__(a, b): return a + (-(b if isinstance(b, R) else R(b)))
    def __mul__(a, b): b = b if isinstance(b, R) else R(b); return R(a.v * b.v, a.dn + b.dn, a.dd + b.dd)
    __rmul__ = __mul__
    def __truediv__(a, b):
        if b.v == 0: raise ZeroDivisionError
        return R(a.v / b.v, a.dn + b.dd, a.dd + b.dn)
    def __pow__(a, k):
        out = R(1)
        for _ in range(k): out = out * a
        return out
def jac(c, h):
    ix = {s: i for i, s in enumerate(SP)}; n = len(SP)
    N = [[0] * len(RX) for _ in SP]; Y = [[0] * len(RX) for _ in SP]
    for j, (a, b) in enumerate(RX):
        for s in a.split('+'): N[ix[s]][j] -= 1; Y[ix[s]][j] += 1
        for s in b.split('+'): N[ix[s]][j] += 1
    v = [R(0)] * len(RX)
    for cj, mode in zip(c, CYC):
        for k in mode: v[k] = v[k] + cj
    return [[sum((v[k] * (N[i][k] * Y[j][k]) for k in range(len(RX)) if N[i][k] * Y[j][k]), R(0)) * h[j]
             for j in range(n)] for i in range(n)]
def charpoly(J):  # Berkowitz, division free: coefficients of det(lambda I - J), highest power first
    n = len(J); vec = [R(1)]
    for k in range(n):
        Rw = [J[k][j] for j in range(k)]; C = [J[i][k] for i in range(k)]; col = [R(1), -J[k][k]]; w = C[:]
        for _ in range(k):
            col.append(-sum((Rw[j] * w[j] for j in range(k)), R(0)))
            w = [sum((J[i][j] * w[j] for j in range(k)), R(0)) for i in range(k)]
        vec = [sum((col[i - j] * vec[j] for j in range(len(vec)) if 0 <= i - j < len(col)), R(0)) for i in range(len(vec) + 1)]
    return vec
def det(M):  # Laplace expansion, division free
    if len(M) == 1: return M[0][0]
    return sum(((M[0][j] if j % 2 == 0 else -M[0][j]) * det([row[:j] + row[j + 1:] for row in M[1:]]) for j in range(len(M))), R(0))
def coeffs(x):  # x: dict name -> R. returns r_k = a_k(hM=0), D_k = a_k(hM=1) - a_k(hM=0)
    c = [x['c0'], x['c1']]
    def a(hM):
        p = charpoly(jac(c, [hM if s == 'M' else x['h' + s] for s in SP]))
        assert all(q.v == 0 for q in p[7:]), 'three conservation laws expected'
        return p[:7]
    a0, a1, a2 = a(R(0)), a(R(1)), a(R(2))
    assert all((a2[k] - 2 * a1[k] + a0[k]).v == 0 for k in range(7)), 'a_k affine in hM'
    return a0, [a1[k] - a0[k] for k in range(7)]
def target(name, x):
    r, D = coeffs(x)
    if name == 'N2':     # E*(r5^2 - r4 r6) + R*(r5 D5 - r6 D4), E = -D6, R = r6  (= E * Y(h*), M6)
        return (-D[6]) * (r[5] * r[5] - r[4] * r[6]) + r[6] * (r[5] * D[5] - r[6] * D[4])
    if name == 'Delta5_r':  # 5x5 Hurwitz determinant of r(lambda) = sum r_k lambda^(6-k)   (M7)
        return det([[r[2 * j - i + 1] if 0 <= 2 * j - i + 1 <= 6 else R(0) for j in range(5)] for i in range(5)])
    raise ValueError(name)
def ev(expr, env):  # tiny parser: integers, names, + - * ^ ( )
    toks = expr.replace('(', ' ( ').replace(')', ' ) ').replace('+', ' + ').replace('-', ' - ').replace('*', ' * ').replace('^', ' ^ ').split()
    pos = [0]
    def peek(): return toks[pos[0]] if pos[0] < len(toks) else None
    def take(): pos[0] += 1; return toks[pos[0] - 1]
    def atom():
        t = take()
        if t == '(': v = add(); assert take() == ')'; return v
        if t == '-': return -atom()
        v = R(int(t)) if t.isdigit() else env[t]
        if peek() == '^': take(); v = v ** int(take())
        return v
    def mul():
        v = atom()
        while peek() == '*': take(); v = v * atom()
        return v
    def add():
        v = mul()
        while peek() in ('+', '-'): v = v + mul() if take() == '+' else v - mul()
        return v
    v = add(); assert pos[0] == len(toks), expr; return v
def main():
    spec = json.load(open(sys.argv[1])); fn = sys.argv[2]; npts = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    t0 = time.time(); h = hashlib.sha256(); terms = []
    with open(fn, 'rb') as f:
        for line in f:
            h.update(line); s = line.decode()
            if s.startswith('#'): continue
            if s.startswith('vars '): V = s.split()[1:]; continue
            if s.startswith('terms '): nterm = int(s.split()[1]); continue
            p = s.split(); terms.append((tuple(map(int, p[:-1])), int(p[-1])))
    assert len(terms) == nterm and all(len(e) == len(V) for e, _ in terms) and len(set(e for e, _ in terms)) == nterm
    print('file', fn, 'sha256', h.hexdigest(), 'terms', nterm, 'vars', len(V), 'read %.1fs' % (time.time() - t0))
    assert spec.get('sha256') in (None, h.hexdigest()), 'hash differs from spec'
    nneg = sum(1 for _, c in terms if c < 0); nz = sum(1 for _, c in terms if c != 0)
    print('negative coefficients', nneg, 'nonzero', nz)
    ok = nneg == 0 and nz > 0
    rng = random.SystemRandom(); degI = max(sum(e) for e, _ in terms); maxdeg = 0
    for k in range(npts):
        t1 = time.time()
        pt = {v: rng.randint(1, 2 ** 64) for v in V}
        env = {v: R(pt[v], 1, 0) for v in V}            # chart variables: degree 1
        mult = R(1)
        try:
            for st in reversed(spec['chain']):            # last substitution first
                num, den = ev(st['num'], env), ev(st['den'], env)
                env[st['var']] = num / den; mult = mult * den ** st['deg']
            rhs = mult * target(spec['target'], env)
            lhs = ev(spec['lhs'], {v: R(pt[v], 1, 0) for v in V})
        except ZeroDivisionError:
            print('point', k, 'hit a zero denominator; redrawn'); continue
        pw = [[1] for _ in V]
        for i, v in enumerate(V):
            mx = max(e[i] for e, _ in terms)
            for _ in range(mx): pw[i].append(pw[i][-1] * pt[v])
        img = 0
        for e, c in terms:
            m = c
            for i, ei in enumerate(e):
                if ei: m *= pw[i][ei]
            img += m
        # lhs*img - rhs = (lhs*img*B - A)/B with A/B = rhs: degree <= max(lhs.dn + degI + rhs.dd, rhs.dn)
        dg = max(lhs.dn + degI + rhs.dd, rhs.dn); maxdeg = max(maxdeg, dg)
        good = lhs.v * img == rhs.v
        ok = ok and good
        print('point', k, 'identity', good, 'DEG bound', dg, 'p_fail <= 2^%.1f' % (__import__('math').log2(dg) - 64), '%.1fs' % (time.time() - t1), flush=True)
    print('RESULT', 'OK' if ok else 'FAIL', json.dumps({'terms': nterm, 'negative': nneg, 'sha256': h.hexdigest(), 'max_deg_bound': maxdeg, 'points': npts, 'seconds': round(time.time() - t0, 1)}))
    return 0 if ok else 1
if __name__ == '__main__': sys.exit(main())
