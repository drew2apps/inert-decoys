"""Polynomial-level adversarial search for A4: monic p, r of degree s, p0<0, r0<0, and along the clamping ray
p_t=r+t(p-r), t>=0, the Hurwitz-certificate conditions of Prop. regH: Delta_{s-1}(t)>0 and (s>=3) Delta_{s-2}(t)>0.
Maximise the quadrant margin (positive = fires) by random restarts + hill climbing.
python3 -I poly_opt.py s seed seconds [mode]   mode: 'hurwitz' (default) or 'hopf' (only Delta_{s-1}>0 on ray)"""
import numpy as np, sys, time
s = int(sys.argv[1]); rng = np.random.default_rng(int(sys.argv[2])); TL = float(sys.argv[3])
mode = sys.argv[4] if len(sys.argv) > 4 else 'hurwitz'
ws = np.logspace(-4, 4, 1200); ts = np.concatenate([np.linspace(0, 1, 120), np.logspace(0.01, 8, 300)])
def hmin(q, ks):
    a = list(q) + [0]*(2*s); H = np.zeros((s, s))
    for i in range(s):
        for j in range(s):
            k = 2*j - i + 1
            H[i, j] = a[k] if 0 <= k <= s else 0
    return [np.linalg.det(H[:k, :k]) for k in ks]
ks = [s-1, s-2] if (mode == 'hurwitz' and s >= 3) else [s-1]
def feasible(p, r):
    if p[-1] >= 0 or r[-1] >= 0: return False
    for t in ts:
        q = r + t*(p - r)
        q = q/np.max(np.abs(q))*1.0
        # scale-free sign test: Hurwitz minors of monic q (re-monic)
        qm = (r + t*(p - r))
        if any(D <= 0 for D in hmin(qm, ks)): return False
        nr = int(np.sum(np.roots(qm).real > 0))
        if nr != (1 if qm[-1] < 0 else 0): return False
    if int(np.sum(np.roots(r).real > 0)) != 1: return False
    return True
def margin(p, r):
    Phi = np.polyval(p, 1j*ws)/np.polyval(r, 1j*ws); sc = np.abs(Phi) + 1e-300
    return np.max(np.minimum(-Phi.real/sc, Phi.imag/sc))
def rand():
    return np.r_[1, rng.standard_normal(s)*np.exp(rng.uniform(-2, 2, s))]
best = -9; nfeas = 0; fires = []
t0 = time.time()
while time.time() - t0 < TL:
    p, r = rand(), rand(); p[-1] = -abs(p[-1]); r[-1] = -abs(r[-1])
    if not feasible(p, r): continue
    nfeas += 1
    cur = margin(p, r)
    for it in range(150):
        dp = 0.1*rng.standard_normal(s+1)*np.abs(p); dr = 0.1*rng.standard_normal(s+1)*np.abs(r); dp[0] = dr[0] = 0
        p2, r2 = p + dp, r + dr
        m2 = margin(p2, r2)
        if m2 > cur and feasible(p2, r2): p, r, cur = p2, r2, m2
        if cur > 0: break
    best = max(best, cur)
    if cur > 0: fires.append((p.tolist(), r.tolist(), cur))
print(f's={s} mode={mode} feasible starts {nfeas} best margin {best:.4f} firing {len(fires)}')
for f in fires[:4]: print(f)
