"""Truncated bivariate Taylor arithmetic (order <= K) over any scalar type (float or ival.IV).

A jet stores Taylor coefficients c[(i, j)] = (d/dx)^i (d/dy)^j f / (i! j!), i + j <= K.  With interval scalars and
the expansion point ranging over a box, every coefficient encloses the range of that derivative over the box
(automatic differentiation in interval arithmetic)."""
from math import factorial

IDX = {}
def idx(K):
    if K not in IDX:
        IDX[K] = [(i, n - i) for n in range(K + 1) for i in range(n, -1, -1)]
    return IDX[K]


class Jet:
    __slots__ = ('c', 'K', 'z')

    def __init__(self, c, K, z):
        self.c = c; self.K = K; self.z = z

    @staticmethod
    def const(v, K, z):
        c = {m: z for m in idx(K)}; c[(0, 0)] = v
        return Jet(c, K, z)

    @staticmethod
    def var(v, which, K, z, one):
        J = Jet.const(v, K, z)
        if K >= 1:
            J.c[(1, 0) if which == 0 else (0, 1)] = one
        return J

    def _lift(self, o):
        return o if isinstance(o, Jet) else Jet.const(o, self.K, self.z)

    def __add__(self, o):
        o = self._lift(o); return Jet({m: self.c[m] + o.c[m] for m in self.c}, self.K, self.z)
    __radd__ = __add__

    def __neg__(self):
        return Jet({m: -v for m, v in self.c.items()}, self.K, self.z)

    def __sub__(self, o):
        o = self._lift(o); return Jet({m: self.c[m] - o.c[m] for m in self.c}, self.K, self.z)

    def __rsub__(self, o):
        return self._lift(o) - self

    def __mul__(self, o):
        if not isinstance(o, Jet):
            return Jet({m: v * o for m, v in self.c.items()}, self.K, self.z)
        out = {m: self.z for m in self.c}
        for (a, b), x in self.c.items():
            if x == 0:
                continue
            for (p, q), y in o.c.items():
                if a + b + p + q <= self.K and not (y == 0):
                    out[(a + p, b + q)] = out[(a + p, b + q)] + x * y
        return Jet(out, self.K, self.z)
    __rmul__ = __mul__

    def recip(self):
        f0 = self.c[(0, 0)]
        g = {m: self.z for m in self.c}
        g[(0, 0)] = 1 / f0
        for m in idx(self.K)[1:]:
            s = self.z
            for (a, b), x in self.c.items():
                if (a, b) == (0, 0) or a > m[0] or b > m[1] or x == 0:
                    continue
                s = s + x * g[(m[0] - a, m[1] - b)]
            g[m] = -(s / f0)
        return Jet(g, self.K, self.z)

    def __truediv__(self, o):
        if not isinstance(o, Jet):
            return Jet({m: v / o for m, v in self.c.items()}, self.K, self.z)
        return self * o.recip()

    def __rtruediv__(self, o):
        return self._lift(o) * self.recip()

    def deriv(self, which):
        """jet of order K-1 of the partial derivative."""
        K = self.K - 1; out = {}
        for (i, j) in idx(K):
            if which == 0:
                out[(i, j)] = self.c[(i + 1, j)] * (i + 1)
            else:
                out[(i, j)] = self.c[(i, j + 1)] * (j + 1)
        return Jet(out, K, self.z)

    def trunc(self, K):
        return Jet({m: self.c[m] for m in idx(K)}, K, self.z)

    def val(self):
        return self.c[(0, 0)]

    def grad(self):
        return [self.c[(1, 0)], self.c[(0, 1)]]

    def hess(self):
        return [[self.c[(2, 0)] * 2, self.c[(1, 1)]], [self.c[(1, 1)], self.c[(0, 2)] * 2]]
