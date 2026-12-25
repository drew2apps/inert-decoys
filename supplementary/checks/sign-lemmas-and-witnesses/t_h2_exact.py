"""check `sign-lemmas-and-witnesses` H2/H1: exact symbolic a_k of NINE, NINE_R (principal minors, own encoding) vs the Lean literals."""
import sys, os, time; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_poly import *
L = '../../results/sign-lemmas-and-witnesses/lean/'
t = time.time(); res = {}
for net in ('NINE', 'NINE_R'):
    V, a = charcoeffs(net)
    res[net] = {k: len(a[k]) for k in a}
    print(net, 'terms a1..a9:', [len(a[k]) for k in range(1, 10)], 'a7..a9 zero:', all(not a[k] for k in (7, 8, 9)), '%.1fs' % (time.time() - t), flush=True)
    import pickle
    pickle.dump((V, a), open('/tmp/r26_%s.pkl' % net, 'wb'))
    if net == 'NINE':
        print(' a6NINE literal equal:', lean_literal(L + 'NineLits.lean', 'a6NINE') == a[6])
        print(' a5NINE literal equal:', lean_literal(L + 'NineLits.lean', 'a5NINE') == a[5])
    else:
        lit = lean_literal(L + 'NineLits.lean', 'a6NINER')
        print(' a6NINER literal equal:', lit == a[6], len(lit), 'neg', sum(c < 0 for c in a[6].values()))
