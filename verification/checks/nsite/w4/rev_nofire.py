"""Strict non-firing survives adding unbinding (reversible binding at every site, unbinding flux lam): the stored
n = 3 strict non-firing witnesses, and their padded n = 4 lifts, with lam = 10^-3 * phi_k at every site, exact."""
import sys, os, json
from fractions import Fraction as Fr
from flint import fmpq_mat, fmpq
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'checks'))
from revclamp import site_rx
from nsite_closed_form import species
from nsite_tools import nR_exact
from firing2 import analyse
from pad import pad

def red(n, x, ph, lam, clamp=None):
    sp = species(n); ix = {s: i for i, s in enumerate(sp)}; m = len(sp)
    J = [[Fr(0)]*m for _ in range(m)]
    for k in range(n):
        v = dict(bE=ph[k]+lam[k], uE=lam[k], cE=ph[k], bF=ph[k]+lam[k], uF=lam[k], cF=ph[k])
        for name, (a, b) in site_rx(k).items():
            net = {}
            for s, c in a.items(): net[s] = net.get(s, 0) - c
            for s, c in b.items(): net[s] = net.get(s, 0) + c
            for s, c in net.items():
                for t, y in a.items(): J[ix[s]][ix[t]] += c*y*v[name]/x[t]
    if clamp:
        for row in J: row[ix[clamp]] = Fr(0)
    P = fmpq_mat(m, m, [fmpq(e.numerator, e.denominator) for r in J for e in r]).charpoly()
    co = [Fr(int(P[i].p), int(P[i].q)) for i in range(m+1)]
    assert all(c == 0 for c in co[:3]); return co[3:]

d = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'checks', 'firing_survey_n5_s1.json')))
out = []
for key, where in (('M1F nofire', 'top'), ('M2E nofire', 'bottom')):
    w = d['3']['witnesses'][key]; X = key.split()[0]
    x = {s: Fr(v) for s, v in w['x'].items()}; phi = [Fr(v) for v in w['phi']]
    for n, xx, ph, XX in ((3, x, phi, X),) + ((4,) + pad(3, x, phi, where, Fr(1, 1000)) + ((X if where == 'top' else 'M3E'),),):
        lam = [f/1000 for f in ph]
        p = red(n, xx, ph, lam); r = red(n, xx, ph, lam, XX); a = analyse(p, r)
        rep = dict(n=n, X=XX, lam='phi/1000', p0_neg=bool(p[0] < 0), nRp=nR_exact(p), nRr=nR_exact(r),
                   fires=bool(a['fires']), strict_nofire=bool(a['strict_nofire']))
        print(rep, flush=True); out.append(rep)
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'rev_nofire.json'), 'w'), indent=1)
