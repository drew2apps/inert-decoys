"""checks/firing.py (patched for the (0, first root) gap) agrees with firing2.analyse on the 12 stored witnesses."""
import json, sys, os
from fractions import Fraction as Fr
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'checks'))
from firing import fires
from nsite_closed_form import species
from nsite_tools import reduced
d = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'checks', 'firing_survey_n5_s1.json')))
exp = {'hopf': True, 'nofire': False}
for n, v in d.items():
    n = int(n); sp = species(n); ix = {s: i for i, s in enumerate(sp)}
    for key, w in v['witnesses'].items():
        X, kind = key.split()
        phi = [Fr(a) for a in w['phi']]; x = {s: Fr(a) for s, a in w['x'].items()}; h = [1/x[s] for s in sp]
        f, _ = fires(reduced(n, phi, h), reduced(n, phi, h, clamp=ix[X]))
        assert f == exp[kind], (n, key); print(n, key, f, flush=True)
