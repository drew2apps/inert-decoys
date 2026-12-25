"""Minimal rigorous interval arithmetic on IEEE doubles (endpoint form, outward rounding by one ulp).

Each basic operation on floats is correctly rounded to nearest (IEEE 754), so the exact result lies within half an
ulp of the computed one; moving each endpoint one ulp outward (math.nextafter) therefore gives a rigorous enclosure.
Used instead of midpoint-radius balls because the boxes here are wide (ball products like Z*Z lose positivity)."""
import math
from fractions import Fraction

INF = float('inf')
_dn = lambda x: math.nextafter(x, -INF)
_up = lambda x: math.nextafter(x, INF)


def _from_fraction(q):
    q = Fraction(q); f = float(q)
    lo = f if Fraction(f) <= q else _dn(f)
    hi = f if Fraction(f) >= q else _up(f)
    return lo, hi


class IV:
    __slots__ = ('lo', 'hi')

    def __init__(self, lo, hi=None):
        if hi is None:
            if isinstance(lo, IV):
                lo, hi = lo.lo, lo.hi
            elif isinstance(lo, (int, Fraction)):
                lo, hi = _from_fraction(lo)
            else:
                hi = lo
        self.lo = float(lo); self.hi = float(hi)

    @staticmethod
    def _c(x):
        return x if isinstance(x, IV) else IV(x)

    def __add__(self, o):
        if not isinstance(o, (IV, int, float, Fraction)):
            return NotImplemented
        o = IV._c(o)
        if o.lo == o.hi == 0.0:
            return self
        if self.lo == self.hi == 0.0:
            return o
        return IV(_dn(self.lo + o.lo), _up(self.hi + o.hi))
    __radd__ = __add__

    def __neg__(self):
        return IV(-self.hi, -self.lo)

    def __sub__(self, o):
        if not isinstance(o, (IV, int, float, Fraction)):
            return NotImplemented
        o = IV._c(o)
        if o.lo == o.hi == 0.0:
            return self
        if self.lo == self.hi == 0.0:
            return -o
        return IV(_dn(self.lo - o.hi), _up(self.hi - o.lo))

    def __rsub__(self, o):
        if not isinstance(o, (IV, int, float, Fraction)):
            return NotImplemented
        return IV._c(o) - self

    def __mul__(self, o):
        if not isinstance(o, (IV, int, float, Fraction)):
            return NotImplemented
        o = IV._c(o)
        if self.lo == self.hi == 0.0 or o.lo == o.hi == 0.0:
            return IV(0.0, 0.0)
        p = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi)
        if any(x != x for x in p):
            return IV(-INF, INF)
        return IV(_dn(min(p)), _up(max(p)))
    __rmul__ = __mul__

    def __truediv__(self, o):
        if not isinstance(o, (IV, int, float, Fraction)):
            return NotImplemented
        o = IV._c(o)
        if o.lo <= 0.0 <= o.hi:
            return IV(-INF, INF)
        return self * IV(_dn(1.0 / o.hi), _up(1.0 / o.lo))

    def __rtruediv__(self, o):
        if not isinstance(o, (IV, int, float, Fraction)):
            return NotImplemented
        return IV._c(o) / self

    def __pow__(self, n):
        assert isinstance(n, int) and n >= 1
        r = self
        for _ in range(n - 1):
            r = r * self
        if n % 2 == 0:
            r = IV(max(r.lo, 0.0), r.hi)
        return r

    def __abs__(self):
        if self.lo >= 0:
            return IV(self.lo, self.hi)
        if self.hi <= 0:
            return IV(-self.hi, -self.lo)
        return IV(0.0, max(-self.lo, self.hi))

    def sqr(self):
        return self ** 2

    # comparisons: "certainly" semantics
    def __lt__(self, o):
        o = IV._c(o); return self.hi < o.lo

    def __le__(self, o):
        o = IV._c(o); return self.hi <= o.lo

    def __gt__(self, o):
        o = IV._c(o); return self.lo > o.hi

    def __ge__(self, o):
        o = IV._c(o); return self.lo >= o.hi

    def __eq__(self, o):
        o = IV._c(o); return self.lo == self.hi == o.lo == o.hi

    def __hash__(self):
        return hash((self.lo, self.hi))

    def is_zero(self):
        return self.lo == 0.0 and self.hi == 0.0

    def is_finite(self):
        return math.isfinite(self.lo) and math.isfinite(self.hi)

    def upper_f(self):
        return self.hi

    def lower_f(self):
        return self.lo

    def mid_f(self):
        return 0.5 * (self.lo + self.hi)

    def hull(self, o):
        o = IV._c(o); return IV(min(self.lo, o.lo), max(self.hi, o.hi))

    def __repr__(self):
        return f'[{self.lo:.6g}, {self.hi:.6g}]'

    def __float__(self):
        return self.mid_f()
