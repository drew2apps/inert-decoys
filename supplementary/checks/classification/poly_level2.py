"""Polynomial level, s=3, WEAKER (regularity-only) ray conditions: no t>0 with an imaginary pair
(Delta2(t)=0 and a1(t)>0), fold condition a1(t*)>0, nR(p)=nR(r)=1, p0<0, r0<0. Does firing occur?"""
import numpy as np, sys
rng = np.random.default_rng(int(sys.argv[1])); NN = int(sys.argv[2])
ws = np.logspace(-4, 4, 3000)
def nRc(q): return int(np.sum(np.roots(q).real > 0))
found = []; tested = 0; d2neg = 0
for _ in range(NN):
    p = np.r_[1, np.exp(rng.uniform(-3, 3, 2))*rng.choice([1, -1], 2), -np.exp(rng.uniform(-3, 3))]
    r = np.r_[1, np.exp(rng.uniform(-3, 3, 2))*rng.choice([1, -1], 2), -np.exp(rng.uniform(-3, 3))]
    if nRc(p) != 1 or nRc(r) != 1: continue
    d = p - r
    c2 = d[1]*d[2]; c1 = r[1]*d[2] + r[2]*d[1] - d[3]; c0 = r[1]*r[2] - r[3]
    bad = False
    for t in np.roots([c2, c1, c0]) if abs(c2) > 0 else ([-c0/c1] if c1 != 0 else []):
        if abs(np.imag(t)) < 1e-12 and np.real(t) > 0 and r[2] + np.real(t)*d[2] > 0: bad = True
    if bad: continue
    if r[3] != p[3]:
        ts = r[3]/(r[3] - p[3])
        if ts > 0 and r[2] + ts*d[2] <= 0: continue   # fold condition: p1 at fold > 0  (p1 = coefficient of lam)
    tested += 1
    Phi = np.polyval(p, 1j*ws)/np.polyval(r, 1j*ws)
    if np.any((Phi.real < 0) & (Phi.imag > 0)):
        found.append((p.tolist(), r.tolist()))
print('admissible', tested, 'firing', len(found))
for f in found[:5]: print(f)
