"""check `markevich-no-hopf` independent re-implementation of BIOMD0000000026 (Markevich, Hoek, Kholodenko 2004).
Source: SBML parsed directly (path given by R23_SBML env var or default cache path below), NOT data/extraction.json.
Own steady-state parametrisation, own reduced Jacobian (elimination of M, MAPKK, MKP3 by conservation),
own characteristic polynomial / Hurwitz / Routh counting. Units: nM, s (SBML: substance nmol, uVol=1 L, default s)."""
import os, re, xml.etree.ElementTree as ET, numpy as np
SBML = os.environ.get('R23_SBML', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', '..', 'design_l1', 'checks', 'realistic-decoys', 'BIOMD0000000026.xml'))

def load(path=SBML):
    t = ET.parse(path).getroot(); ns = t.tag.split('}')[0] + '}'
    sp = [s.attrib['id'] for s in t.iter(ns + 'species')]
    par = {p.attrib['id']: float(p.attrib['value']) for p in t.iter(ns + 'parameter')}
    rx = []   # list of (reactant dict, product dict, k)
    for r in t.iter(ns + 'reaction'):
        rea = [x.attrib['species'] for x in r.find(ns + 'listOfReactants')]
        pro = [x.attrib['species'] for x in r.find(ns + 'listOfProducts')]
        law = ' '.join(e.text.strip() for e in r.find(ns + 'kineticLaw').iter() if e.text and e.text.strip())
        toks = [w for w in law.split() if w != 'uVol']
        # forms seen: "kf A B kr C" (reversible) or "kf C" (irreversible); verify tokens are mass action
        kf = toks[0]; assert kf in par
        assert toks[1:1 + len(rea)] == rea, (r.attrib['id'], toks)
        rx.append((rea, pro, par[kf]))
        rest = toks[1 + len(rea):]
        if rest:
            kr = rest[0]; assert kr in par and rest[1:] == pro, (r.attrib['id'], toks)
            rx.append((pro, rea, par[kr]))
    return sp, rx, par

SP, RX, PAR = load()
NS = len(SP); NR = len(RX); ix = {s: i for i, s in enumerate(SP)}
N = np.zeros((NS, NR)); Y = np.zeros((NR, NS))
for j, (a, b, k) in enumerate(RX):
    for s in a: N[ix[s], j] -= 1; Y[j, ix[s]] += 1
    for s in b: N[ix[s], j] += 1
K0 = np.array([k for _, _, k in RX])
P = PAR  # by name: k1 k_1 k2 k3 k_3 k4 h1 h_1 h2 h3 h_3 h4 h_4 h5 h6 h_6

def _knames():
    t = ET.parse(SBML).getroot(); ns = t.tag.split('}')[0] + '}'; names = []
    for r in t.iter(ns + 'reaction'):
        law = [w for w in ' '.join(e.text.strip() for e in r.find(ns + 'kineticLaw').iter() if e.text and e.text.strip()).split() if w != 'uVol']
        names.append(law[0]); nre = len([x for x in r.find(ns + 'listOfReactants')])
        if len(law) > 1 + nre: names.append(law[1 + nre])
    return names
KNAMES = _knames()

def kdict_to_vec(d): return np.array([d[n] for n in KNAMES])

# conservation: total ERK, MEK, MKP3 (derived from left null space check below)
LAW = {'ERK': ['M', 'Mp', 'Mpp', 'M_MAPKK', 'Mp_MAPKK', 'Mpp_MKP3', 'Mp_MKP3_dep', 'Mp_MKP3', 'M_MKP3'],
       'MEK': ['MAPKK', 'M_MAPKK', 'Mp_MAPKK'], 'MKP': ['MKP3', 'Mpp_MKP3', 'Mp_MKP3_dep', 'Mp_MKP3', 'M_MKP3']}
Wc = np.zeros((3, NS))
for i, (nm, l) in enumerate(LAW.items()):
    for s in l: Wc[i, ix[s]] = 1
assert np.abs(Wc @ N).max() == 0 and np.linalg.matrix_rank(N) == NS - 3

def ss(M, E, F, d):
    """positive steady state from free (M, MAPKK, MKP3); d = dict of named constants.  Derived independently:
    complex balances + flux balances k2*ME = h5*MpF (M) and k4*MpE = h2*MppF (Mpp)."""
    M, E, F = np.broadcast_arrays(*map(np.asarray, (M, E, F)))
    ME = d['k1'] * M * E / (d['k_1'] + d['k2'])
    MpF = d['k2'] * ME / d['h5']
    Mp = MpF * (d['h_4'] + d['h5']) / (d['h4'] * F)
    MpE = d['k3'] * Mp * E / (d['k_3'] + d['k4'])
    MppF = d['k4'] * MpE / d['h2']
    Mpp = MppF * (d['h_1'] + d['h2']) / (d['h1'] * F)
    Xd = (d['h2'] * MppF + d['h_3'] * Mp * F) / d['h3']
    MF = (d['h5'] * MpF + d['h_6'] * M * F) / d['h6']
    v = dict(M=M, Mp=Mp, Mpp=Mpp, MAPKK=E, MKP3=F, M_MAPKK=ME, Mp_MAPKK=MpE, Mpp_MKP3=MppF,
             Mp_MKP3_dep=Xd, Mp_MKP3=MpF, M_MKP3=MF)
    return np.stack([v[s] for s in SP], -1)

def f(x, k): return (k * np.prod(x[..., None, :] ** Y, -1)) @ N.T

def J(x, k):
    """analytic mass-action Jacobian dF_i/dx_s = sum_j N_ij k_j Y_js prod x^Y / x_s (all Y<=1 here)."""
    x = np.asarray(x); out = np.zeros(x.shape[:-1] + (NS, NS))
    for j in range(NR):
        sp = np.where(Y[j] > 0)[0]
        for s in sp:
            others = [o for o in sp if o != s]
            dv = k[j] * (np.prod([x[..., o] for o in others], 0) if others else np.ones(x.shape[:-1]))
            out[..., :, s] += N[:, j] * dv[..., None]
    return out

ELIM = [ix['M'], ix['MAPKK'], ix['MKP3']]   # eliminated by the 3 conservation laws
KEEP = [i for i in range(NS) if i not in ELIM]
# x_elim = T - C x_keep with C = Wc[:,KEEP] (each law has coefficient 1 on its eliminated species)
assert np.allclose(Wc[:, ELIM], np.eye(3))
C = Wc[:, KEEP]
def Jred(x, k):
    Jf = J(x, k)
    return Jf[..., KEEP, :][..., :, KEEP] - Jf[..., KEEP, :][..., :, ELIM] @ C

def charpoly(A):
    """coefficients a0=1,a1..an of det(lambda I - A) (batched, via eigvals-free Faddeev-LeVerrier)."""
    n = A.shape[-1]; I = np.eye(n); Mk = np.zeros_like(A); a = [np.ones(A.shape[:-2])]
    for kk in range(1, n + 1):
        Mk = A @ Mk + a[-1][..., None, None] * I
        a.append(-np.trace(A @ Mk, axis1=-2, axis2=-1) / kk)
    return np.stack(a, -1)

def hurwitz(a):
    """leading principal minors H1..Hn of Hurwitz matrix for a0 l^n + a1 l^(n-1)+...+an (batched)."""
    n = a.shape[-1] - 1; Hm = np.zeros(a.shape[:-1] + (n, n))
    for i in range(n):
        for j in range(n):
            idx = 2 * (j + 1) - (i + 1)
            if 0 <= idx <= n: Hm[..., i, j] = a[..., idx]
    return np.stack([np.linalg.det(Hm[..., :m, :m]) for m in range(1, n + 1)], -1)

def totals(x): return x @ Wc.T
