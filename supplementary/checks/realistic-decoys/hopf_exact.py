"""Exact certification of the two claimed Hopf points.

Family: hold the core steady state x fixed (it stays an exact steady state of the extended system for any
free-decoy level z, with XZ = kon*x_X*z/koff), and move s = z/z0.  Along this path everything is exactly
rational, so the characteristic polynomial of the reduced extended system and its Hurwitz determinants are
exact.  A sign change of H_{n-1} with a_n > 0 and H_1..H_{n-2} > 0 at both ends brackets a simple pair of
purely imaginary eigenvalues, i.e. a Hopf point, and gives transversality in s.
Usage: python3 -I hopf_exact.py <X> <key>"""
import os as _os
_HERE = _os.path.dirname(_os.path.abspath(__file__))
import sys; sys.path.insert(0, __file__.rpartition("/")[0] or ".")
import json, sympy as sp, mymodel as MM, exact_core as E

lam = sp.Symbol('lam')
D = _os.path.join(_HERE, '..', '..', 'studies', 'realistic-decoys') + '/'


def ext_rx(X, kon, koff):
    """extra reactions on the extended species list [SPECIES..., Z, XZ]"""
    iX, iZ, iW = MM.IX[X], MM.NS, MM.NS + 1
    on = ({iX: 1, iZ: 1}, {iX: -1, iZ: -1, iW: 1}, kon)
    off = ({iW: 1}, {iX: 1, iZ: 1, iW: -1}, koff)
    return [on, off]


def ext_rhs_jac(xe, X, kon, koff):
    ex = ext_rx(X, kon, koff)
    return MM.rhs(xe, ex), MM.jac(xe, ex)


def hurwitz_minors(coeffs):
    """exact leading principal minors H_1..H_n of the Hurwitz matrix of a0 l^n + ... + an"""
    a = list(coeffs); n = len(a) - 1
    H = sp.zeros(n, n)
    for i in range(n):
        for j in range(n):
            k = 2 * (j + 1) - (i + 1)
            if 0 <= k <= n:
                H[i, j] = a[k]
    return [H[:m, :m].det(method="berkowitz") for m in range(1, n + 1)]


def analyse(X, key, svals):
    r = json.load(open(D + 'frontier.json'))[X][key]
    kon = sp.Rational(E.rat(r['kon_per_M_s'] / 1e9))
    koff = sp.Rational(E.rat(r['koff']))
    x = E.state(r['free'])
    xX = x[MM.IX[X]]
    alpha = sp.Rational(E.rat(r['alpha']))
    z0 = alpha / kon
    out = []
    for s in svals:
        z = sp.Rational(s) * z0
        XZ = kon * xX * z / koff
        xe = list(x) + [z, XZ]
        F, J = ext_rhs_jac(xe, X, kon, koff)
        assert all(sp.simplify(v) == 0 for v in F), 's=%s not a steady state' % s
        co = sp.Poly(J.charpoly(lam).as_expr(), lam).all_coeffs()
        k = 0
        while co[-1] == 0:
            co = co[:-1]; k += 1
        assert k == 4, f'expected 4 structural zeros, got {k}'
        if co[0] < 0:
            co = [-c for c in co]
        rhp, note = E.routh_rhp_count(co)
        Hs = hurwitz_minors(co)
        n = len(co) - 1
        out.append(dict(s=str(s), Ztot=float(z + XZ), rhp=rhp, note=note,
                        an=sp.sign(co[-1]), Hn1=sp.sign(Hs[n - 2]), Hn=sp.sign(Hs[n - 1]),
                        Hsigns=[int(sp.sign(h)) for h in Hs]))
        print(f"  s={str(s):>10s} Ztot={out[-1]['Ztot']:10.1f}  RHP={rhp} ({note})  "
              f"sign a_n={out[-1]['an']}  sign H_(n-1)={out[-1]['Hn1']}  Hsigns={out[-1]['Hsigns']}", flush=True)
    return out


if __name__ == '__main__':
    X, key = sys.argv[1], sys.argv[2]
    svals = [sp.Rational(v) for v in sys.argv[3].split(',')] if len(sys.argv) > 3 else \
        [sp.Rational(9, 10), sp.Rational(99, 100), 1, sp.Rational(101, 100), sp.Rational(11, 10)]
    print(X, key)
    res = analyse(X, key, svals)
    json.dump(res, open(f'hopf_exact_{X}_{key}.json', 'w'), indent=1, default=str)
