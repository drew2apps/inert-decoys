"""Thm 33(a) (Thm 4.4) for DFC_R, the first two positivity facts: Delta3 and Delta4 of the pencil Q_t = r + t lambda D
(decoy on ME) have no negative coefficient, with nonzero parts of t-degree zero and of top t-degree.
recipes/pencil_d34/delta34.py (builder 1, slices by the exponents of (t, c0, c1)).  Expected: Delta3 698,511 terms
(t^0 part 115,321); Delta4 33,846,152 terms (t^0 part 4,948,694, t^4 part 6,531,345); no negative coefficient.
DFC (the same code): Delta3 14,085, Delta4 184,279 terms.  About 5 minutes, 0.2 GB.
Planted control --plant flip: one coefficient of r3 negated: must FAIL.
usage: python3 -I pencil_d34.py [--plant flip]"""
import sys, os, re, subprocess
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
from lib import runinfo as RI
plant = sys.argv[sys.argv.index('--plant') + 1] if '--plant' in sys.argv else None
env = dict(os.environ, **({'PLANT': plant} if plant else {}))
S = os.path.join(ROOT, 'recipes', 'pencil_d34', 'delta34.py')
EXP = {('DFC', 3): (14085, 3849, None), ('DFC', 4): (184279, 41121, None),
       ('DFC_R', 3): (698511, 115321, None), ('DFC_R', 4): (33846152, 4948694, 6531345)}
ok = True; got = {}
for net in (('DFC_R',) if plant else ('DFC', 'DFC_R')):
    p = subprocess.run([sys.executable, '-I', S, net] + (['3'] if plant else []), env=env, capture_output=True, text=True)
    RI.log(p.stdout.strip()); ok &= p.returncode == 0
    for m in re.finditer(r'(\w+) Delta(\d): (\d+) terms, (\d+) negative; t\^0 part (\d+) terms; t\^(\d+) part (\d+) terms', p.stdout):
        net_, k, n, ng, n0, td, ntop = m.group(1), int(m.group(2)), int(m.group(3)), int(m.group(4)), int(m.group(5)), int(m.group(6)), int(m.group(7))
        e = EXP[(net_, k)]
        good = ng == 0 and n == e[0] and n0 == e[1] and (e[2] is None or ntop == e[2]) and n0 > 0 and ntop > 0
        got['%s D%d' % (net_, k)] = [n, ng]; ok &= good
        RI.log(('PASS ' if good else 'FAIL ') + '%s Delta%d: %d terms, %d negative, t^0 %d, t^%d %d' % (net_, k, n, ng, n0, td, ntop))
ok &= len(got) == (1 if plant else 4)
RI.finish(ok, counts=got, plant=plant)
