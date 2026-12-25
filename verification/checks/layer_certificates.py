"""Theorem "layer": polynomial Lyapunov certificates for the decoy-free DFC layer at the paper's rate constants.

Each certificate (data/layer/...) gives V, eta and Gram matrices; the verifier (checks/layer/layer_verify.py) rebuilds
the vector field from the reaction list and checks, in exact rationals:
  -grad V . f - eta |f^|^2 = sum of (nonnegative multiplier) x (Gram quadratic form)   coefficient by coefficient,
every Gram matrix symmetric positive definite (exact LDL^T), eta > 0, rates = the paper's, totals = the claimed ones.
Also: a plain-Fraction evaluation of both sides at random rational points (no flint), and the exact tiling of the
three families of totals by the segments (no gaps, every end point on its family).
  --set quick : the segment [17/2, 9] (contains the fold u2 and the middle equilibrium) + 4 single classes + point check of all
                24 segments + tiling   (about 3 min)
  --set full  : all 24 segments, 18 single classes, 8 census classes (rates from the file), point checks, tiling (about 35 min)
  --set compact : the 13 compact certificates (certs/layer_compact) with the second, compact verifier (about 50 min)
  --mutate M  : planted error on the class certificate seg_test_u8 (must be rejected): eta_neg, gram, vcoef, centre,
                total, swap, diag
"""
import sys, os, json, re, copy, subprocess, glob
from fractions import Fraction as Fr
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, 'checks', 'layer'))
from lib import runinfo as RI
import layer_verify, layer_pointcheck
DATA = os.environ.get('VERIFY_DATA', os.path.join(ROOT, 'data'))
L = os.path.join(DATA, 'layer')


def lay(u): return (Fr(85, 4) - u, Fr(16) - u, Fr(6))
def mppf(u): return (Fr(85, 4) - u, Fr(16), Fr(6) - u)
def epsf(r): E = r * Fr(85, 4); return (Fr(85, 4), E, Fr(3, 8) * E)
def fr(s): return Fr(s.replace('over', '/'))


def expected(name):
    """the totals each file must certify, read from its name (theta_a, theta_b)."""
    m = re.match(r'seg_layer_MppF_u(.+)_to_(.+)\.json', name)
    if m: return list(mppf(fr(m[1])) + mppf(fr(m[2])))
    m = re.match(r'seg_layer_u(.+)_to_(.+)\.json', name)
    if m: return list(lay(fr(m[1])) + lay(fr(m[2])))
    m = re.match(r'cert_layer_u(.+)\.json', name)
    if m: return list(lay(fr(m[1])) * 2)
    m = re.match(r'seg_eps(\d+over\d+)\.json', name)
    if m: return list(epsf(fr(m[1])) * 2)
    if name in ('seg_test_u8.json', 'cert_bistable_u8.json'): return list(lay(Fr(8)) * 2)
    m = re.match(r'seg_epsfam_(.+)_(.+)_(.+)_to_(.+)_(.+)_(.+)\.json', name)
    if m: return [fr(m[i]) for i in range(1, 7)]
    return None


def tiling():
    th = lambda p: ([Fr(v) for v in json.load(open(p))['theta_a']], [Fr(v) for v in json.load(open(p))['theta_b']])
    fams = {'layer (85/4-u, 16-u, 6)': ('seg_layer_u', lambda t: (Fr(85, 4) - t[0], t[2] == 6 and Fr(85, 4) - t[0] == Fr(16) - t[1]), (Fr(0), Fr(31, 2)), 12),
            'MppF (85/4-u, 16, 6-u)': ('seg_layer_MppF', lambda t: (Fr(85, 4) - t[0], t[1] == 16 and Fr(85, 4) - t[0] == Fr(6) - t[2]), (Fr(0), Fr(51, 10)), 6),
            'E_T/S_T (85/4, r S, 3/8 r S)': ('seg_epsfam', lambda t: (t[1] / t[0], t[0] == Fr(85, 4) and t[2] == Fr(3, 8) * t[1]), (Fr(1, 100), Fr(64, 85)), 6)}
    ok = True; res = {}
    for name, (pre, par, cover, nexp) in fams.items():
        ivs = []
        for f in glob.glob(os.path.join(L, 'segments', pre + '*.json')):
            if pre == 'seg_layer_u' and 'MppF' in f: continue
            a, b = th(f); pa, pb = par(a), par(b)
            ok &= pa[1] and pb[1]
            ivs.append((pa[0], pb[0]))
        ivs.sort()
        gaps = [(ivs[i][1], ivs[i + 1][0]) for i in range(len(ivs) - 1) if ivs[i][1] != ivs[i + 1][0]]
        good = not gaps and (ivs[0][0], ivs[-1][1]) == cover and len(ivs) == nexp
        ok &= good
        res[name] = dict(n=len(ivs), cover=[str(ivs[0][0]), str(ivs[-1][1])], gaps=len(gaps))
        RI.log('tiling %-30s %d segments, cover [%s, %s], gaps %d' % (name, len(ivs), ivs[0][0], ivs[-1][1], len(gaps)))
    return ok, res


def verify_file(path, rates='paper'):
    exp = None if rates == 'file' else expected(os.path.basename(path))
    r = layer_verify.verify(path, exp, rates)
    if rates == 'file':      # census classes: rates from the file, flagged as not the paper's on purpose
        good = r['identity_exact'] and r['grams_pd'] and r['grams_symmetric'] and r['eta_pos']
    else:
        good = r['VERIFIED']
    RI.log('%-70s %s  (%s s)' % (os.path.basename(path), 'verified' if good else 'NOT VERIFIED', r['seconds']))
    return good


def mutate(kind):
    C = json.load(open(os.path.join(L, 'classes', 'seg_test_u8.json')))
    if kind == 'eta_neg': C['eta'] = str(-Fr(C['eta']))
    elif kind == 'gram':
        v = Fr(C['G'][5][2][3]) * (1 + Fr(1, 10 ** 12)); C['G'][5][2][3] = C['G'][5][3][2] = str(v)
    elif kind == 'vcoef':
        m, cf = C['V'][17]; C['V'][17] = [m, str(Fr(cf) + Fr(1, 10 ** 30))]
    elif kind == 'centre': C['centre'] = '1/3'
    elif kind == 'total': C['theta_a'] = C['theta_b'] = ['53/4', '8', '61/10']
    elif kind == 'swap': C['G'][20], C['G'][21] = C['G'][21], C['G'][20]
    elif kind == 'diag': C['G'][10][0][0] = str(-Fr(C['G'][10][0][0]))
    else: raise ValueError(kind)
    p = os.path.join(ROOT, 'out', 'tmp', 'mutant_seg_test_u8.json'); os.makedirs(os.path.dirname(p), exist_ok=True)
    json.dump(C, open(p, 'w'))
    r = layer_verify.verify(p, [Fr(53, 4), Fr(8), Fr(6)] * 2, 'paper')
    RI.log('mutant %s: VERIFIED = %s' % (kind, r['VERIFIED']))
    return r['VERIFIED']


if __name__ == '__main__':
    a = sys.argv[1:]
    if not os.path.isdir(L):
        print('data/layer not found: download the certificate archive (see README) and unpack it into data/')
        RI.finish(False, error='data missing')
    if '--mutate' in a:
        v = mutate(a[a.index('--mutate') + 1])
        RI.finish(v, mutant=a[a.index('--mutate') + 1])
    st = a[a.index('--set') + 1] if '--set' in a else 'quick'
    seg = sorted(glob.glob(os.path.join(L, 'segments', '*.json')))
    cls = sorted(glob.glob(os.path.join(L, 'classes', '*.json')))
    cen = sorted(glob.glob(os.path.join(L, 'census', '*.json')))
    ok = True; n = 0
    if st == 'compact':
        for f in sorted(glob.glob(os.path.join(ROOT, 'certs', 'layer_compact', '*.json'))):
            p = subprocess.run([sys.executable, '-I', os.path.join(ROOT, 'checks', 'layer', 'compact_verify.py'), 'verify', f],
                               capture_output=True, text=True)
            good = 'VERIFIED' in p.stdout and 'NOT VERIFIED' not in p.stdout and p.returncode == 0
            ok &= good; n += 1
            RI.log(os.path.basename(f), 'verified' if good else 'NOT VERIFIED', p.stdout.strip().splitlines()[-1][-120:] if p.stdout.strip() else p.stderr[-300:])
        RI.finish(ok, set=st, files=n)
    tok, tres = tiling(); ok &= tok
    for f in [x for x in seg + cls if json.load(open(x)).get('kind') in ('segment', 'class-affine')]:   # plain-Fraction point check
        r = layer_pointcheck.main(f, 2, 1)
        ok &= all(r)
    RI.log('point checks (plain Fractions, 2 random rational points each):', len(seg) + len(cls), 'files', 'all equal' if ok else 'MISMATCH')
    if st == 'quick':
        todo = [f for f in seg if os.path.basename(f) == 'seg_layer_u17over2_to_9.json']
        todo += [f for f in cls if os.path.basename(f) in ('cert_bistable_u8.json', 'seg_test_u8.json', 'seg_eps1over20.json', 'cert_layer_u7.json')]
        for f in todo:
            ok &= verify_file(f); n += 1
    else:
        for f in seg + cls:
            ok &= verify_file(f); n += 1
        for f in cen:
            ok &= verify_file(f, 'file'); n += 1
        ok &= len(seg) == 24
    RI.finish(ok, set=st, verified_files=n, segments=len(seg), classes=len(cls), tiling=tres)
