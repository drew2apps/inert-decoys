"""Adversarial search in the DFC (certified regular, s=6): saddles with r0<0, maximise quadrant margin.
python3 -I dfc_r0neg_search.py seed seconds"""
import numpy as np, sys, time, json
rng = np.random.default_rng(int(sys.argv[1])); TL = float(sys.argv[2])
names = ['M','Mp','Mpp','E','F','ME','MpE','MppF','MpF']
R = [({'M':1,'E':1},{'ME':1}),({'ME':1},{'Mp':1,'E':1}),({'Mp':1,'E':1},{'MpE':1}),({'MpE':1},{'Mpp':1,'E':1}),
     ({'Mpp':1,'F':1},{'MppF':1}),({'MppF':1},{'Mp':1,'F':1}),({'Mp':1,'F':1},{'MpF':1}),({'MpF':1},{'M':1,'F':1})]
n, m = 9, 8
N = np.zeros((n, m)); Y = np.zeros((m, n))
for j, (a, b) in enumerate(R):
    for s_, c in a.items(): N[names.index(s_), j] -= c; Y[j, names.index(s_)] = c
    for s_, c in b.items(): N[names.index(s_), j] += c
ws = np.logspace(-5, 4, 1500)
def polys(la, lb, lh, X=None):
    a, b = np.exp(la), np.exp(lb); v = np.array([a, a, b, b, b, b, a, a]); h = np.exp(lh)
    if X is not None: h = h.copy(); h[X] = 0
    J = N @ np.diag(v) @ Y @ np.diag(h)
    return np.real(np.poly(J))[:7]
def margin(p, r):
    Phi = np.polyval(p, 1j*ws)/np.polyval(r, 1j*ws); sc = np.abs(Phi) + 1e-300
    return np.max(np.minimum(-Phi.real/sc, Phi.imag/sc))
best = {X: (-9, None) for X in range(n)}; cnt = {X: 0 for X in range(n)}; fire = []
t0 = time.time()
while time.time() - t0 < TL:
    la, lb = rng.uniform(-3, 3, 2); lh = rng.uniform(-4, 4, n)
    p = polys(la, lb, lh)
    if p[-1] >= 0: continue
    for X in range(n):
        r = polys(la, lb, lh, X)
        if r[-1] >= 0: continue
        cnt[X] += 1
        x = np.r_[la, lb, lh]; cur = margin(p, r)
        for it in range(60):
            x2 = np.clip(x + 0.3*rng.standard_normal(len(x)), -5, 5)
            p2 = polys(x2[0], x2[1], x2[2:]); r2 = polys(x2[0], x2[1], x2[2:], X)
            if p2[-1] >= 0 or r2[-1] >= 0: continue
            m2 = margin(p2, r2)
            if m2 > cur: x, cur = x2, m2
        if cur > best[X][0]: best[X] = (cur, x.tolist())
        if cur > 0: fire.append((X, x.tolist(), cur))
print('saddle starts with r0<0 per species', {names[X]: cnt[X] for X in range(n)})
print('best margin per species', {names[X]: round(best[X][0], 4) for X in range(n)})
print('firing candidates', len(fire))
json.dump(dict(best=best, fire=fire[:50]), open(f'dfc_r0neg_{sys.argv[1]}.json', 'w'))
