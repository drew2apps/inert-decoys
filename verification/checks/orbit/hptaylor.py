"""High-precision Taylor integrator for the full slow-fast system (quadratic right-hand side), used ONLY to produce
accurate nodes for the validated tube (the tube's defect bound is rigorous whatever the node values are).
Arb numbers are used as high-precision floats here (midpoints are kept; radii are discarded)."""
import flint
from flint import arb
K = (2, 1, 1, 0.25, 0.5, 0.125, 16, 4)
class HPOrbit:
    def __init__(self, x0, eps_num, eps_den, N=36, tol=arb(10)**-34):
        self.N = N; self.tol = tol
        self.eps = arb(eps_num)/arb(eps_den)
        self.kon, self.koff, self.Zt = arb(1)/148, arb(1)/74, arb(16)
        self.k = [arb(c) for c in K]
        self.ts = [0.0]; self.xs = [[arb(float(v)) for v in x0]]; self.cache = {}
    def coeffs(self, x):
        N = self.N; k = self.k
        X = [[xi] + [arb(0)]*N for xi in x]       # series of the 7 state variables
        def ser_mul(a, b, n): return sum((a[i]*b[n - i] for i in range(n + 1)), arb(0))
        for n in range(N):
            Mp, Mpp, ME, MpE, MppF, MpF, U = [X[i] for i in range(7)]
            # build needed series coefficients up to n (cheap: linear combinations)
            Mser = [(arb(85)/4 if m == 0 else arb(0)) - U[m] - sum((X[i][m] for i in range(6)), arb(0)) for m in range(n + 1)]
            Eser = [(arb(16) if m == 0 else arb(0)) - U[m] - ME[m] - MpE[m] for m in range(n + 1)]
            Fser = [(arb(6) if m == 0 else arb(0)) - MppF[m] - MpF[m] for m in range(n + 1)]
            ZU = [(self.Zt if m == 0 else arb(0)) - U[m] for m in range(n + 1)]
            v1 = k[0]*ser_mul(Mser, Eser, n); v2 = k[1]*ME[n]; v3 = k[2]*ser_mul(Mp, Eser, n); v4 = k[3]*MpE[n]
            v5 = k[4]*ser_mul(Mpp, Fser, n); v6 = k[5]*MppF[n]; v7 = k[6]*ser_mul(Mp, Fser, n); v8 = k[7]*MpF[n]
            w = self.kon*ser_mul(MpE, ZU, n) - self.koff*U[n]; ew = self.eps*w
            f = [v2 - v3 + v6 - v7, v4 - v5, v1 - v2, v3 - v4 - ew, v5 - v6, v7 - v8, ew]
            for i in range(7): X[i][n + 1] = (f[i]/(n + 1)).mid()
        return X
    def step_size(self, X):
        N = self.N
        a = max(max(abs(float(X[i][N].mid())) for i in range(7)), 1e-300)
        b = max(max(abs(float(X[i][N - 1].mid())) for i in range(7)), 1e-300)
        h = min((1e-34/a)**(1.0/N), (1e-34/b)**(1.0/(N - 1)))
        return float.fromhex(float(h*0.9).hex())     # any float works; it is used exactly
    def advance_to(self, T):
        while self.ts[-1] < T:
            x = self.xs[-1]; X = self.coeffs(x); h = self.step_size(X)
            self.cache = {len(self.ts) - 1: X}
            tau = arb(h)
            xn = [self.horner(X[i], tau).mid() for i in range(7)]
            self.ts.append(self.ts[-1] + h); self.xs.append(xn)
            # keep the step start time exactly representable: recompute h as the float difference
    def horner(self, c, tau):
        acc = arb(0)
        for v in reversed(c): acc = acc*tau + v
        return acc
    def at(self, t):
        """x(t) and f(x(t)) in high precision (t a float or an arb)."""
        import bisect
        tf = float(t.mid()) if isinstance(t, arb) else t
        if tf > self.ts[-1]: self.advance_to(tf)
        kk = max(bisect.bisect_right(self.ts, tf) - 1, 0)
        if kk not in self.cache: self.cache = {kk: self.coeffs(self.xs[kk])}
        X = self.cache[kk]; tau = (t if isinstance(t, arb) else arb(t)) - arb(self.ts[kk])
        x = [self.horner(X[i], tau).mid() for i in range(7)]
        dX = [[(j + 1)*X[i][j + 1] for j in range(self.N)] for i in range(7)]
        f = [self.horner(dX[i], tau).mid() for i in range(7)]
        return x, f
