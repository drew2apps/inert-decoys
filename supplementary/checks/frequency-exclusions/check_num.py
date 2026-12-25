"""check `frequency-exclusions` numerics (computed): fast evaluation of b_k, d_k from the independent build checklib, firing margins.
zeta = D/R, Phi = P/R = 1 + hX zeta at l = i w. margin(z) = min(Im z, -Re z)/|z| (> 0 <=> z in open Q2)."""
import os
os.environ.setdefault('OMP_NUM_THREADS', '1'); os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, sympy as sp
import checklib as L

_cache = {}
def model(net, X):
    k = (net, X)
    if k in _cache: return _cache[k]
    G, a = L.coeffs(net); b, d = L.bd(a, X); c = G['c']
    Vs = list(L.H) + list(c)
    fb = sp.lambdify(Vs, b, 'numpy'); fd = sp.lambdify(Vs, d, 'numpy')
    # normalisers: sum of |terms| of b6, d6
    def absum(p):
        P = sp.Poly(p, *Vs); return sp.lambdify(Vs, sum(abs(cf) * sp.Mul(*[v ** e for v, e in zip(Vs, mo)]) for mo, cf in P.terms()), 'numpy')
    nb6, nd6 = absum(b[6]), absum(d[6])
    M = dict(net=net, X=X, i=L.SPEC.index(X), nv=len(Vs), nc=len(c), fb=fb, fd=fd, nb6=nb6, nd6=nd6)
    _cache[k] = M; return M

def bdval(M, x):
    """x: positive values of all variables (h of 9 species incl. hX, then c).  Returns b, d arrays (degree 6)."""
    b = np.array([float(v) for v in M['fb'](*x)]); d = np.array([float(v) for v in M['fd'](*x)])
    return b, d

def wgrid(b, n=3000, lo=-9, hi=4):
    s = abs(b[1]); return s * np.logspace(lo, hi, n)

def ev(co, w):
    l = 1j * w; r = np.zeros_like(l)
    for cf in co: r = r * l + cf
    return r

def zeta_margin(b, d, w):
    R = ev(b, w); D = ev(d, w); z = D / R
    m = np.minimum(z.imag, -z.real) / np.abs(z); return m, z

def phi_margin(b, d, hX, w):
    R = ev(b, w); P = ev(b + hX * d, w); z = P / R
    return np.minimum(z.imag, -z.real) / np.abs(z)

def stab(co):
    r = np.roots(co); return -r.real.max() / np.abs(r).max()
