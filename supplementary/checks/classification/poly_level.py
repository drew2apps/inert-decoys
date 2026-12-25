"""Polynomial-level test of A4 for s=3: random monic cubics p, r with p0<0, r0<0 such that along the ray
p_t = r + t(p-r), t>=0, a1(t)>0 and Delta2(t)=a1 a2 - a0 > 0 (what the Hurwitz certificate of regularity gives).
Does firing (Phi(i w) in open Q2) occur?  python3 -I poly_level.py seed n"""
import numpy as np, sys
rng = np.random.default_rng(int(sys.argv[1])); NN = int(sys.argv[2])
ws = np.logspace(-4, 4, 3000); ts = np.concatenate([np.linspace(0, 1, 200), np.logspace(0, 6, 400)])
found = []; tested = 0
for _ in range(NN):
    p = np.r_[1, np.exp(rng.uniform(-3, 3, 2)), -np.exp(rng.uniform(-3, 3))]
    r = np.r_[1, np.exp(rng.uniform(-3, 3, 2)) * rng.choice([1, 1, 1, -1], 2), -np.exp(rng.uniform(-3, 3))]
    # ray conditions (closed form: a1(t) affine, Delta2(t) quadratic in t) -> check on dense t grid incl. t=0
    A = r[None, :] + ts[:, None] * (p - r)[None, :]
    a1, a2, a0 = A[:, 1], A[:, 2], A[:, 3]
    if np.any(a1 <= 0) or np.any(a1 * a2 - a0 <= 0): continue
    # Delta2 quadratic in t: check minimum exactly
    c2 = (p[1]-r[1])*(p[2]-r[2]); c1 = r[1]*(p[2]-r[2]) + r[2]*(p[1]-r[1]) - (p[3]-r[3]); c0 = r[1]*r[2] - r[3]
    if c2 > 0:
        tm = -c1/(2*c2)
        if tm > 0 and c0 + c1*tm + c2*tm*tm <= 0: continue
    if c2 < 0: continue  # Delta2 -> -inf as t -> inf
    tested += 1
    Phi = np.polyval(p, 1j*ws)/np.polyval(r, 1j*ws)
    if np.any((Phi.real < 0) & (Phi.imag > 0)):
        found.append((p.tolist(), r.tolist()))
print('admissible pairs', tested, 'firing', len(found))
for f in found[:5]: print(f)
