"""check `markevich-no-hopf`: the SBML this review parsed vs the repo's data/extraction.json (constants and stoichiometry, same order)."""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from rmodel import RX, SP, KNAMES, PAR
X = json.load(open(os.environ.get('R23_EXTR', '../../data/extraction.json')))['BIOMD0000000026']
assert X['species'] == SP, (X['species'], SP)
for j, (r, (a, b, k)) in enumerate(zip(X['reactions'], RX)):
    assert Fr(r['k']) == Fr(repr(k)), (j, r['k'], k)
    nu = {SP[int(s)]: int(Fr(v)) for s, v in r['nu'].items()}
    mine = {}
    for s in a: mine[s] = mine.get(s, 0) - 1
    for s in b: mine[s] = mine.get(s, 0) + 1
    assert nu == {s: v for s, v in mine.items() if v}, (j, nu, mine)
print('SBML (own parse) == extraction.json: 11 species, 16 mass-action reactions, constants', [KNAMES[j] + '=' + repr(RX[j][2]) for j in range(16)])
