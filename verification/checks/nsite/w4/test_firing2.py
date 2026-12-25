import json, sys, os
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'checks'))
from firing2 import analyse
from nsite_closed_form import species
from nsite_tools import reduced
d = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'checks', 'firing_survey_n5_s1.json')))
for n, v in d.items():
    n = int(n); sp = species(n); ix = {s: i for i, s in enumerate(sp)}
    for key, w in v['witnesses'].items():
        X = key.split()[0]
        phi = [Fr(a) for a in w['phi']]; x = {s: Fr(a) for s, a in w['x'].items()}
        h = [1/x[s] for s in sp]
        p = reduced(n, phi, h); r = reduced(n, phi, h, clamp=ix[X])
        print(n, key, analyse(p, r), flush=True)
