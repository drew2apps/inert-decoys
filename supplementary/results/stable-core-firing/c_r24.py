"""Independent re-verification of check `decoy-criterion`'s 8 counterexamples (task (4)): convert check `decoy-criterion`'s format, then
(i) verify2.py (sympy, from the reaction strings) and (ii) this study's Lean generator (pair + core Hurwitz in the kernel).
u, v for the Lean pair check are recomputed here (flint nullspace), not taken from check `decoy-criterion`."""
import json, sys
from fractions import Fraction as Fr
sys.path.insert(0, '../decoy-criterion'); import qlib
R = json.load(open('../../checks/decoy-criterion/converse_counterexamples.json'))
out = []
for e in R:
    rx = [tuple(r.split('>')) for r in e['reactions']]
    X = e['X']; sp_ = qlib.NETS[e['net']][0] + ['Z', X + 'Z']
    N, Y = qlib.matrices(sp_, rx)
    x = [Fr(t) for t in e['x']]; k = [Fr(t) for t in e['k']]
    v = []
    for r in range(len(rx)):
        f = k[r]
        for s in range(len(sp_)): f *= x[s] ** Y[s][r]
        v.append(f)
    J = qlib.jac(N, Y, v, x); w = Fr(e['omega'])
    u, vv = qlib.kernel_vector(J, w)
    out.append(dict(witness=dict(net=e['net'], X=X, species=sp_, reactions=rx, k=e['k'], x=e['x'], omega=e['omega'],
                                 u=[str(t) for t in u], v=[str(t) for t in vv])))
json.dump(out, open('check_converted.json', 'w'), indent=1)
print('converted', len(out))
