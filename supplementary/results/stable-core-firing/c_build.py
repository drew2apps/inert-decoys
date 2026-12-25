import sys, time, pickle
import clib
net = sys.argv[1]
t = time.time()
S = clib.setup(net)
a = clib.reduce(clib.coeffs(S))
print(net, 'degree', len(a) - 1, 'terms', [len(x) for x in a], round(time.time() - t, 1), 's')
for x in a[1:]:
    neg = sum(1 for e, c in zip(x.monoms(), x.coeffs()) if c < 0)
    print('  terms', len(x), 'neg', neg)
