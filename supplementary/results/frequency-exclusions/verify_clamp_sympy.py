"""Independent sympy check of the closed-form clamped fold certificates (clamp_certs.py) and of the coefficient
sign facts used in the low-frequency proofs: d5 of ME has only positive coefficients; b5 of Mp likewise."""
import os, sys, sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import verify_sympy as V
ok = True
for net in sys.argv[1:] or ['NINE', 'NINE_R']:
    H, C, a = V.coeffs(net); h = dict(zip(V.SPEC, H))
    v1 = C[0] + (C[2] if net == 'NINE_R' else 0); v5 = C[1] + (C[4] if net == 'NINE_R' else 0)
    L = lambda *s: sum(h[x] for x in s)
    cert = {'M': (L('E', 'ME') * v1, 1), 'E': (L('M', 'ME') * v1, 1), 'Mpp': (L('F', 'MppF') * v5, 1),
            'F': (L('Mpp', 'MppF') * v5, 1),
            'ME': (L('M', 'E') * L('Mpp', 'F', 'MppF') * v1 * v5, L('M', 'E') * v1 + L('Mpp', 'F', 'MppF') * v5),
            'MppF': (L('Mpp', 'F') * L('M', 'E', 'ME') * v5 * v1, L('Mpp', 'F') * v5 + L('M', 'E', 'ME') * v1)}
    Vs = list(H) + list(C)
    for X, (sig, mu) in cert.items():
        hX = h[X]; b5 = a[5].subs(hX, 0); b6 = a[6].subs(hX, 0)
        P = sp.Poly(sp.expand(sig * b5 - mu * b6), *Vs)
        neg = sum(1 for c in P.coeffs() if c < 0); good = neg == 0 and not P.is_zero; ok &= good
        print(net, X, 'clamped fold: P terms', len(P.coeffs()), 'negative', neg, 'OK' if good else 'FAIL', flush=True)
    for X, kind in (('ME', 'd5'), ('MppF', 'd5'), ('Mp', 'b5')):
        hX = h[X]; f = sp.diff(a[5], hX) if kind == 'd5' else a[5].subs(hX, 0)
        Pf = sp.Poly(sp.expand(f), *Vs); neg = sum(1 for c in Pf.coeffs() if c < 0); good = neg == 0 and not Pf.is_zero
        ok &= good; print(net, X, kind, 'terms', len(Pf.coeffs()), 'negative', neg, 'OK' if good else 'FAIL', flush=True)
print('SYMPY CLAMP OK' if ok else 'SYMPY CLAMP FAIL'); sys.exit(0 if ok else 1)
