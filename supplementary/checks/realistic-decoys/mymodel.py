"""Independent re-implementation of BIOMD0000000026 (Markevich-Hoek-Kholodenko 2004, ordered elementary
MAPK dual phosphorylation), written independently of studies/realistic-decoys.

Built twice, independently: (a) from data/extraction.json (exact rational stoichiometry + rate constants),
(b) from the raw SBML XML.  The two builds are cross-checked.  Units: nM, s (SBML substance nmol / uVol = 1 L).

Everything here is exact (Fraction / sympy Rational) unless a function name says float.
"""
import os as _os
_HERE = _os.path.dirname(_os.path.abspath(__file__))
from fractions import Fraction as Fr
import json, os, xml.etree.ElementTree as ET
import sympy as sp

EXTRACT = _os.path.join(_HERE, '..', '..', 'data', 'extraction.json')
# Path to a local copy of the curated SBML, used only by build_from_sbml() for the cross-check; set
# CRN_SBML_26 to a downloaded BIOMD0000000026.xml to repeat it. The default build reads data/extraction.json.
SBML = _os.environ.get('CRN_SBML_26', _os.path.join(_HERE, 'BIOMD0000000026.xml'))
MID = 'BIOMD0000000026'


def build_from_extraction(path=EXTRACT):
    d = json.load(open(path))[MID]
    species = list(d['species'])
    rx = []
    for r in d['reactions']:
        alpha = {int(k): int(v) for k, v in r['alpha'].items()}
        nu = {int(k): int(v) for k, v in r['nu'].items()}
        rx.append((alpha, nu, Fr(r['k'])))
    init = [Fr(v) for v in d['init']]
    return species, rx, init


def build_from_sbml(path=SBML):
    """Own SBML parse: species, mass-action reactions with explicit kf (and kr where the law is reversible)."""
    root = ET.parse(path).getroot(); ns = root.tag.split('}')[0] + '}'
    species = [s.attrib['id'] for s in root.iter(ns + 'species')]
    par = {p.attrib['id']: Fr(p.attrib['value']) for p in root.iter(ns + 'parameter')}
    idx = {s: i for i, s in enumerate(species)}
    rx = []
    names = []
    for r in root.iter(ns + 'reaction'):
        rea = [x.attrib['species'] for x in r.find(ns + 'listOfReactants')]
        pro = [x.attrib['species'] for x in r.find(ns + 'listOfProducts')]
        law = ' '.join(e.text.strip() for e in r.find(ns + 'kineticLaw').iter() if e.text and e.text.strip())
        toks = [w for w in law.split() if w != 'uVol']
        assert toks[0] in par and toks[1:1 + len(rea)] == rea, (r.attrib['id'], toks)

        def mk(src, dst, k):
            alpha = {}
            for s in src:
                alpha[idx[s]] = alpha.get(idx[s], 0) + 1
            nu = {i: -c for i, c in alpha.items()}
            for s in dst:
                nu[idx[s]] = nu.get(idx[s], 0) + 1
            return ({i: c for i, c in alpha.items()}, {i: c for i, c in nu.items() if c != 0}, k)
        rx.append(mk(rea, pro, par[toks[0]])); names.append(toks[0])
        rest = toks[1 + len(rea):]
        if rest:
            assert rest[0] in par and rest[1:] == pro, (r.attrib['id'], toks)
            rx.append(mk(pro, rea, par[rest[0]])); names.append(rest[0])
    init = []
    for s in root.iter(ns + 'species'):
        a = s.attrib
        init.append(Fr(a.get('initialConcentration', a.get('initialAmount', '0'))))
    return species, rx, init, names, par


SPECIES, RX, INIT = build_from_extraction()
SP2, RX2, INIT2, KNAMES, PAR = build_from_sbml()
assert SPECIES == SP2, (SPECIES, SP2)
assert len(RX) == len(RX2)
for (a1, n1, k1), (a2, n2, k2) in zip(RX, RX2):
    assert a1 == a2 and n1 == n2 and k1 == k2, ((a1, n1, k1), (a2, n2, k2))
assert INIT == INIT2
NS = len(SPECIES); NR = len(RX)
IX = {s: i for i, s in enumerate(SPECIES)}
K = {n: PAR[n] for n in KNAMES}

# conservation laws, found (not assumed) from the integer left null space of the stoichiometric matrix
Nmat = sp.zeros(NS, NR)
for j, (al, nu, k) in enumerate(RX):
    for i, c in nu.items():
        Nmat[i, j] = c
LEFTNULL = Nmat.T.nullspace()  # columns of W^T ; each is a conservation vector


def law_members(vec):
    return [SPECIES[i] for i in range(NS) if vec[i] != 0]


def rhs(x, extra=()):
    """Exact mass-action RHS. x: list of NS values (+ extra appended for decoy species).
    extra: list of (alpha dict, nu dict, k) extra reactions over the extended species list."""
    n = len(x)
    out = [sp.Integer(0)] * n
    for al, nu, k in list(RX) + list(extra):
        v = sp.Integer(k.numerator) / k.denominator if isinstance(k, Fr) else sp.nsimplify(k)
        for i, c in al.items():
            v *= x[i] ** c
        for i, c in nu.items():
            out[i] += c * v
    return out


def jac(x, extra=()):
    n = len(x)
    J = sp.zeros(n, n)
    for al, nu, k in list(RX) + list(extra):
        kk = sp.Integer(k.numerator) / k.denominator if isinstance(k, Fr) else sp.nsimplify(k)
        for s, cs in al.items():
            # d/dx_s of k * prod x^alpha
            dv = kk * cs * x[s] ** (cs - 1)
            for i, c in al.items():
                if i != s:
                    dv *= x[i] ** c
            for i, c in nu.items():
                J[i, s] += c * dv
    return J


def steady_state(M, E, F):
    """Exact positive steady state from free (M, MAPKK, MKP3).  Derivation (independent):
      ME  : k1*M*E = (k_1+k2)*ME
      Mp  : from MpF = h4*Mp*F/(h_4+h5) and the M-balance k2*ME = h5*MpF
      MpE : k3*Mp*E = (k_3+k4)*MpE
      Mpp : from MppF = h1*Mpp*F/(h_1+h2) and the Mpp-balance k4*MpE = h2*MppF
      dep : h3*dep = h2*MppF + h_3*Mp*F ;  MF : h6*MF = h5*MpF + h_6*M*F
    The remaining balance (Mp) is implied by total-ERK conservation; asserted below."""
    M, E, F = sp.nsimplify(M), sp.nsimplify(E), sp.nsimplify(F)
    k = {n: sp.Rational(v.numerator, v.denominator) for n, v in K.items()}
    ME = k['k1'] * M * E / (k['k_1'] + k['k2'])
    MpF = k['k2'] * ME / k['h5']
    Mp = MpF * (k['h_4'] + k['h5']) / (k['h4'] * F)
    MpE = k['k3'] * Mp * E / (k['k_3'] + k['k4'])
    MppF = k['k4'] * MpE / k['h2']
    Mpp = MppF * (k['h_1'] + k['h2']) / (k['h1'] * F)
    dep = (k['h2'] * MppF + k['h_3'] * Mp * F) / k['h3']
    MF = (k['h5'] * MpF + k['h_6'] * M * F) / k['h6']
    v = dict(M=M, Mp=Mp, Mpp=Mpp, MAPKK=E, MKP3=F, M_MAPKK=ME, Mp_MAPKK=MpE,
             Mpp_MKP3=MppF, Mp_MKP3_dep=dep, Mp_MKP3=MpF, M_MKP3=MF)
    x = [sp.simplify(v[s]) for s in SPECIES]
    assert all(sp.simplify(r) == 0 for r in rhs(x)), 'not a steady state'
    return x


LAW = {'ERK': ['M', 'Mp', 'Mpp', 'M_MAPKK', 'Mp_MAPKK', 'Mpp_MKP3', 'Mp_MKP3_dep', 'Mp_MKP3', 'M_MKP3'],
       'MEK': ['MAPKK', 'M_MAPKK', 'Mp_MAPKK'],
       'MKP': ['MKP3', 'Mpp_MKP3', 'Mp_MKP3_dep', 'Mp_MKP3', 'M_MKP3']}
# verify each named pool really is conserved (W N = 0) and that they span the left null space
_W = sp.zeros(3, NS)
for _i, (_n, _l) in enumerate(LAW.items()):
    for _s in _l:
        _W[_i, IX[_s]] = 1
assert (_W * Nmat) == sp.zeros(3, NR)
assert _W.rank() == len(LEFTNULL) == 3 and Nmat.rank() == NS - 3


def totals(x):
    """Totals in the three conserved pools (verified conserved above)."""
    return {n: sp.simplify(sum(x[IX[s]] for s in l)) for n, l in LAW.items()}


def char_polys(x, Xname, lam=None):
    """Exact P(lam) = det(lam I - J) and R_X(lam) = det(lam I - J) with row/col X deleted."""
    lam = lam or sp.Symbol('lam')
    J = jac(x)
    n = NS
    P = sp.expand(sp.det(lam * sp.eye(n) - J, method='berkowitz'))
    keep = [i for i in range(n) if i != IX[Xname]]
    Jm = (lam * sp.eye(n) - J)[keep, keep]
    R = sp.expand(sp.det(Jm, method='berkowitz'))
    return sp.Poly(P, lam), sp.Poly(R, lam)


if __name__ == '__main__':
    print('species', SPECIES)
    print('n reactions', NR)
    print('rate constants', {n: str(v) for n, v in K.items()})
    print('conservation laws:')
    for vec in LEFTNULL:
        print('   ', law_members(vec), [vec[i] for i in range(NS) if vec[i] != 0])
    x = steady_state(500, 50, 100)
    print('example ss totals', {k: sp.nsimplify(v) for k, v in totals(x).items()})
