import sys, numpy as np
exec(open('tube.py').read().split("T, Tinv, Tf = make_T(P5n)")[0].replace("print(WHICH, 'steps', len(nodes) - 1, flush=True)", ""))
sstar = (np.linalg.inv(np.column_stack([vm, Bm])) @ (ysn - em))[0]
print('s* (target) =', sstar, ' s_end', s_end)
for sv in [6.5, 7.0, 7.3, 7.5, 7.56, 7.6, 7.7, 7.8, s_end]:
    z = sols.sol(sg*sv) if abs(sv) <= abs(s_end) else None
    x = em + sg*sv*vm + Bm @ z; d = x - ysn
    f = np.array(fastsys.fast(list(x), um))
    print('s=%.3f dist=%.3e sqrtV=%.3e den=ds/dt=%.3e' % (sv, np.linalg.norm(d), np.sqrt(d @ Pb @ d), wm @ f))
