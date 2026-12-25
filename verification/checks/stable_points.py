"""Prop. stable: the 29 exact rational points (decoys on Mp, E, F, MpE, MpF in DFC and DFC_R; certs/stable_points/*.json)
are rebuilt from the reaction list with the binder added (plain Fractions, Faddeev-LeVerrier characteristic polynomial,
Routh arrays; checks/stable/checklib.py).  At each point: the witness's reaction list equals DFC (DFC_R) plus the binder;
all rate constants and concentrations positive; exact steady state; the extended characteristic polynomial has exactly
four zero coefficients; lambda^2 + omega^2 divides the reduced polynomial and the quotient is Routh-stable (simple pair,
all other roots stable); the core polynomial has exactly three zeros and is Routh-stable; transversality:
Re d lambda/dz != 0 exactly (chi_ext is affine in the free decoy z).  Summary: 29 points, all ten (network, species)
combinations, binder share between 92.5 % and 99.9998 %.
Planted control --plant omega: every omega multiplied by 1 + 1/1000 (the pair must no longer divide): must FAIL.
usage: python3 -I stable_points.py [--plant omega]"""
import sys, os, json, glob
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, 'checks', 'stable'))
from fractions import Fraction as Fr
from checklib import *
from lib import runinfo as RI
PLANT = sys.argv[sys.argv.index('--plant') + 1] if '--plant' in sys.argv else None


def load():
    D = os.path.join(ROOT, 'certs', 'stable_points')
    out = []
    for f in sorted(glob.glob(os.path.join(D, 'cex_*.json'))) + [os.path.join(D, 'check_converted.json')]:
        d = json.load(open(f)); d = d if isinstance(d, list) else [d]
        for j, it in enumerate(d):
            out.append((os.path.basename(f) + ':%d' % j, it['witness']))
    return out


def ext_chi(sp2, rx2, k, x):
    N, Y = stoich(sp2, rx2); n = len(sp2)
    v = []
    for r in range(len(rx2)):
        f = k[r]
        for s in range(n): f *= x[s] ** Y[s][r]
        v.append(f)
    ss = all(sum(N[a][r] * v[r] for r in range(len(v))) == 0 for a in range(n))
    return charpoly(jac(N, Y, v, x)), ss, n - rank(N)

def cval(p_high, w):
    re, im = ipoly_at_iw(p_high); return peval(re, w), peval(im, w)

def run(name, w):
    net, X = w['net'], w['X']; sp, rx = NETS[net]; n = len(sp)
    rxw = ['%s>%s' % tuple(r) for r in w['reactions']]
    binder = [X + '+Z>' + X + 'Z', X + 'Z>' + X + '+Z']
    okrx = rxw == rx + binder and w['species'] == sp + ['Z', X + 'Z']
    k = [Fr(e) for e in w['k']]; x = [Fr(e) for e in w['x']]; om = Fr(w['omega']) * (Fr(1001, 1000) if PLANT == 'omega' else 1)
    pos = all(e > 0 for e in k + x) and om > 0
    chi, ss, clx = ext_chi(w['species'], rxw, k, x)
    nz = len(chi) - len(ptrim(chi))       # number of trailing zeros
    Pext = strip(chi, clx)
    q, rem = pdivmod(list(reversed(Pext)), [om * om, Fr(0), Fr(1)])
    rest = routh_stable(list(reversed(q))) if not rem else False
    core, ssc, cl = ext_chi(sp, rx, k[:len(rx)], x[:n])
    nzc = len(core) - len(ptrim(core))
    cstab = routh_stable(strip(core, cl))
    # transversality in z
    iz = w['species'].index('Z'); x1 = list(x); x1[iz] += 1
    iXZ = w['species'].index(X + 'Z'); x1[iXZ] = x[iXZ] * x1[iz] / x[iz]     # keeps steady state with same k
    chi1, ss1, _ = ext_chi(w['species'], rxw, k, x1)
    d1 = [a - b for a, b in zip(chi1, chi)]
    dchi = list(reversed(pderiv(list(reversed(chi)))))
    ar, ai = cval(d1, om); br, bi = cval(dchi, om)
    # dl/dz = -(a)/(b), complex
    den = br * br + bi * bi; re_dl = -(ar * br + ai * bi) / den
    share = x[iXZ] / (x[iXZ] + x[sp.index(X)])
    return dict(name=name, net=net, X=X, omega=str(om), rx_ok=okrx, pos=pos, ext_steady=ss and ss1, zeros_ext=nz, cl_ext=clx,
                pair_divides=not rem, rest_stable=rest, core_zeros=nzc, cl_core=cl, core_stable=cstab,
                transversal=re_dl != 0, re_dlambda_dz=float(re_dl), binder_share=float(share))

allok = True; res = []
for name, w in load():
    r = run(name, w); res.append(r)
    ok = r['rx_ok'] and r['pos'] and r['ext_steady'] and r['zeros_ext'] == r['cl_ext'] and r['pair_divides'] and r['rest_stable'] \
        and r['core_zeros'] == r['cl_core'] and r['core_stable'] and r['transversal']
    allok &= ok
    RI.log(('OK  ' if ok else 'BAD ') + '%s %s X=%s omega=%s share=%.6f' % (name, r['net'], r['X'], r['omega'], r['binder_share']))
combos = sorted({(r['net'], r['X']) for r in res})
sh = [r['binder_share'] for r in res]
RI.log('%d points, %d combinations %s; binder share %.4f .. %.6f' % (len(res), len(combos), combos, min(sh), max(sh)))
allok &= len(res) == 29 and len(combos) == 10 and round(min(sh), 3) == 0.925 and round(max(sh), 6) == 0.999998
RI.finish(allok, points=len(res), combinations=len(combos), share_min=round(min(sh), 5), share_max=round(max(sh), 7), plant=PLANT)
