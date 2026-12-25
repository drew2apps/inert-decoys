"""Exact flint re-check of every cert_*.json (sigma*T - mu*C = P >= 0, P != 0, sigma > 0)."""
import sys, glob, json, os
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import certify
ok = True
for fn in sys.argv[1:] or sorted(glob.glob(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'cert_*.json'))):
    D = json.load(open(fn))
    sig = [(tuple(e), Fr(v)) for e, v in D['sigma']]; mu = [(tuple(e), Fr(v)) for e, v in D['mu']]
    good, nP, neg = certify.check(D['net'], D['X'], D['target'], sig, mu); ok &= good
    print(os.path.basename(fn), D['net'], D['X'], D['target'], 'P terms', nP, 'negative', neg, 'OK' if good else 'FAIL')
print('CERTS OK' if ok else 'CERTS FAIL'); sys.exit(0 if ok else 1)
