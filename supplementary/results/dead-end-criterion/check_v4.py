"""Sanity: reproduce F2's V4 coefficients from (*) at x* (floats)."""
import numpy as np, d1lib as L
net = L.setup('NINE')
sp = net['sp']  # M Mp Mpp E F ME MpE MppF MpF
x = np.array([1/100, 40, 300, 1/10, 80, 1, 3/100, 1/5000, 3/100])
a, b = 500., 4000.
v = np.array([a, a, b, b, b, b, a, a])
p, r = L.aug_polys(net, x, v, 'M', 'F', 1000.)
print('p', p); print('r', r)
print('F2 a6(0)=', -8821820968000000000000000000/9, ' a7/w=', 662681537096000000000000000/27, ' a1/w', 200027/2000)
print('counts n0, ninf', L.counts(p, r), ' RHP(p)', L.n_rhp(p))
print(L.hopf_ws(p, r, np.logspace(-2, 6, 4000)))
