"""Theorem D (state dependence for all other species, all n >= 2): base witnesses, exact.
For X in {M0, M1, M2, E, F} (n = 2) and X in {M1E, M2F} (n = 3): an exact steady state with p0 < 0 and r0 > 0, and one
with p0 < 0 and r0 < 0. p0, r0 computed from the exact characteristic polynomial of J = K(phi) diag(h) (not from the
closed form), and compared with the closed form. Lifting (shift and padding, see FINDINGS) extends these to every n."""
import random, json, os, sys
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from nsite_closed_form import species
from nsite_tools import reduced, P_closed
rnd = random.Random(20261219)
targets = {2: ['M0', 'M1', 'M2', 'E', 'F'], 3: ['M1E', 'M2F']}
out = {}
for n, Xs in targets.items():
    sp = species(n); ix = {s: i for i, s in enumerate(sp)}
    need = {(X, sg) for X in Xs for sg in (1, -1)}
    tries = 0
    while need and tries < 200000:
        tries += 1
        x = {s: Fr(rnd.randint(1, 64), 8)*Fr(2)**rnd.randint(-6, 6) for s in sp}
        P = P_closed(n, x)
        if P >= 0: continue
        for X in Xs:
            # r0 / (phi^3 prod h) = x_X dP/dx_X ; closed-form sign first
            xx = dict(x); xx[X] = Fr(0); H = P_closed(n, xx); G = (P - H)/x[X]
            sg = 1 if G > 0 else -1
            if (X, sg) in need:
                phi = [Fr(rnd.randint(1, 9), rnd.randint(1, 9)) for _ in range(n)]
                h = [1/x[s] for s in sp]
                p = reduced(n, phi, h); r = reduced(n, phi, h, clamp=ix[X])
                ph3 = 1
                for f in phi: ph3 *= f**3
                ph = 1
                for v in h: ph *= v
                assert p[0] == ph3*ph*P and r[0] == ph3*ph*x[X]*G
                assert p[0] < 0 and (r[0] > 0) == (sg > 0)
                out[f'n{n} {X} r0{"+" if sg > 0 else "-"}'] = dict(phi=[str(f) for f in phi], x={s: str(v) for s, v in x.items()},
                                                                   p0=str(p[0]), r0=str(r[0]))
                need.discard((X, sg))
    print(n, 'tries', tries, 'missing', sorted(need))
    assert not need
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'state_dependence.json'), 'w'), indent=1)
print('ok', len(out), 'witnesses')
