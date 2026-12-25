"""check `markevich-no-hopf`: exact-ish rate constants at E2's certified Hopf points (cert_pubtotals_026 = A, cert_near_026 = B).
k_j = v_j / x^alpha_j with v interpolated at the midpoint of the certified crossing interval (as E2 defines it);
rounded to 15 significant digits (decimal strings) for the exact symbolic runs."""
import json, os, sys
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rmodel import KNAMES, Y
E2 = os.environ.get('R23_E2', '../../studies/markevich-oscillation-points')
def kpoint(fn):
    d = json.load(open(os.path.join(E2, fn))); c = d['crossings'][0]; t = (Fr(c['lo']) + Fr(c['hi'])) / 2
    x = [Fr(s) for s in d['x']]
    v = [(1 - t) * Fr(a) + t * Fr(b) for a, b in zip(d['v0'], d['v1'])]
    k = []
    for j in range(len(v)):
        den = Fr(1)
        for s in range(len(x)):
            if Y[j, s]: den *= x[s]
        k.append(v[j] / den)
    return {n: '%.15g' % float(kk) for n, kk in zip(KNAMES, k)}, [float(a) for a in x]
if __name__ == '__main__':
    for fn in ['cert_pubtotals_026.json', 'cert_near_026.json']:
        print(fn, kpoint(fn)[0])
