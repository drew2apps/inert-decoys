"""Padding lemma, constructive check. An n-site state (x, phi) is extended to an (n+1)-site state by a new site at the
top (new M_{n+1}, M_nE, M_{n+1}F) or at the bottom (indices shifted by one; new M_0, M_0E, M_1F), with new
concentrations eps*xi and new flux eps*psi (xi = psi = 1). The always-complexes are carried along: M_1F by top
padding, M_{n-1}E -> M_nE by bottom padding. Claim (proof in FINDINGS): J(eps) = J_0 + eps J_1 with J_0 block
triangular, so p_{n+1} -> p_n * chi, r_{n+1} -> r_n * chi coefficientwise, chi = (lam+psi/xi)^3, and strict
non-firing / (double zero with H1) persist for small eps.
Usage: python3 -I pad.py   (lifts the stored n = 3 strict non-firing witnesses to n = 4..NMAX, exact)"""
import sys, os, json, time
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'checks'))
from nsite_closed_form import species
from nsite_tools import reduced, nR_exact
from firing2 import analyse

def pad(n, x, phi, where, eps):
    if where == 'top':
        y = dict(x); y[f'M{n+1}'] = eps; y[f'M{n}E'] = eps; y[f'M{n+1}F'] = eps
        return y, list(phi) + [eps]
    y = {}
    for s, v in x.items():
        if s in ('E', 'F'): y[s] = v; continue
        j = int(s[1:].rstrip('EF')); suf = s[1 + len(str(j)):]
        y[f'M{j+1}{suf}'] = v
    y['M0'] = eps; y['M0E'] = eps; y['M1F'] = eps
    return y, [eps] + list(phi)

def state_report(n, x, phi, X):
    sp = species(n); ix = {s: i for i, s in enumerate(sp)}; h = [1/x[s] for s in sp]
    p = reduced(n, phi, h); r = reduced(n, phi, h, clamp=ix[X])
    a = analyse(p, r)
    return dict(n=n, X=X, p0_neg=bool(p[0] < 0), r0_pos=bool(r[0] > 0), nRp=nR_exact(p), nRr=nR_exact(r), fires=bool(a['fires']),
                strict_nofire=bool(a['strict_nofire']), W_neg=bool(a['W'] < 0))

if __name__ == '__main__':
    NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    d = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'checks', 'firing_survey_n5_s1.json')))
    out = []
    for key, where in (('M1F nofire', 'top'), ('M2E nofire', 'bottom')):
        w = d['3']['witnesses'][key]
        x = {s: Fr(v) for s, v in w['x'].items()}; phi = [Fr(v) for v in w['phi']]
        n = 3; X = key.split()[0]
        rep = state_report(n, x, phi, X); print(rep, flush=True); out.append(rep)
        assert rep['strict_nofire']
        while n < NMAX:
            eps = Fr(1, 1000)
            while True:
                y, ph = pad(n, x, phi, where, eps)
                Xn = X if where == 'top' else f'M{n}E'
                t0 = time.time(); rep = state_report(n+1, y, ph, Xn); rep['eps'] = str(eps); rep['s'] = round(time.time()-t0, 1)
                print(rep, flush=True)
                if rep['strict_nofire'] and rep['p0_neg']: break
                eps /= 10
                assert eps > Fr(1, 10**12)
            out.append(rep); n += 1; x, phi, X = y, ph, Xn
    json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'pad_nofire.json'), 'w'), indent=1)
