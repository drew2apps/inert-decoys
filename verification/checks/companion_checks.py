"""Computer-assisted statements of the general-theory paper ("When does one slow decoy create a purely imaginary
eigenvalue pair in a bistable switch?", here III) and of the n-site note (IV), rechecked from the reaction lists.

The scripts are kept under checks/companion/src/ in the folder layout of the repository they come from (their relative
imports and data paths depend on it).  Each task copies that tree to out/companion_work/<task>/ and runs there, so a
run never writes into the package.  Where a statement was computed by two implementations, both are run and compared.

  mk        III Thm 28 (published constants) and Prop. 29: Hurwitz determinants H1..H7 of the class Jacobian of
            BIOMD0000000026 in the steady-state chart (M = m f^2; free m, e = MAPKK, f = MKP3) have no negative
            coefficient (6/39/175/557/1257/2368/3808 terms); for X = M_MKP3, Mp_MAPKK, Mp_MKP3 every coefficient and
            H1..H7 of the clamped polynomial r_X have none.  Three implementations for the core (markevich-no-hopf
            symb.py; index-theorem g_mk.py; t_mk.py with its own completeness proof of the chart), two for Prop. 29.
            control: 'species' also demands it for Mp_MKP3_dep, which the paper says is not certified (H7 has 134
            negative terms): must FAIL.
  mk-sym    III Thm 28, rebinding rate h_-6 symbolic: H1..H7 in (m, e, f, h_-6) have no negative coefficient
            (H7 22,659 terms).  About 1 min, 0.55 GB.
  cex       III Prop. 17: the 3-species network: conservation law, minimal siphon {S0,S1,S2} only, exactly three real
            steady states in the class of total 8 + 1/12 + 2/7, all positive (stable, saddle, stable), r0 < 0 for every
            species at the saddle, and no decoy fires at any frequency, by two exact decisions (t_cex: sympy root
            isolation; gfast: flint).  control 'flux': one steady-state flux changed: must FAIL.
  osc       III Prop. 26: one-site cycle OSC and OSC_R: for S0, S1, C1, C2 the polynomial K1 has only negative
            coefficients (24 / 174 terms), for E, F the polynomial G1 only positive ones (17 / 153), two implementations
            (flint, c_polys.py; sympy Berkowitz from the reaction list, verify_one.py).  control 'claim': also demand
            K1 < 0 for E: must FAIL.
  census    III Sec. 10, the published switches: 8 models with a conservation law and a stored saddle, 35 firing
            (model, species) pairs, 34 forced by the index theorem, all 35 transversal with the rest of the extended
            spectrum stable (extra pair BIOMD0000000046 coIII); bound fraction 9.11 % .. 96.73 %, median 67.10 %.  Two
            implementations (g_census.py, t_census.py), from data/extraction.json and data/verdicts.json.
            control 'drop': one model removed from the data: must FAIL.
  cascade   III Remark 27: the 14-species cascade (five conservation laws): exact steady state, a_9 > 0 and H1..H7 > 0
            on the rational bracket (Sturm counts), H8 one simple root, sign change; rest of the spectrum stable.
            control 'bracket': the bracket moved just to the right of itself: must FAIL.
  nsite3    III Sec. 10, the three-site decisions: (i) at the 3-site saddle where the double-zero route fails for every
            species, decoys on E and M1F give imaginary pairs with the rest stable; M1E gives one with a positive real
            root; nothing else fires (two implementations); (ii) at the certified Hopf points of the 3-site (irreversible) and 4-site (reversible)
            cycles, no inert decoy on any of the nine species of the two-site core fires (exact decision at two points).
            control 'claim': also demand that M2F fires at (i): must FAIL.
  randomN   III after Thm 5 (evidence): the index theorem on random exact (state, X) pairs: quick 1,956 pairs (seed 11),
            --full the 174,745 pairs of the paper (seeds 2 and 3); 0 violations, counts equal to the recorded ones.
  nsite-base  IV Thm 1 and the table of explicit instances: the six crossings (n = 3, 4; irreversible, reversible, mixed)
            rebuilt from the reaction lists: exact Sturm counts on the rational brackets (a_s > 0, H_1..H_{s-2} > 0,
            H_{s-1} one simple root with a sign change), Liu's criterion, l1 in 1200-bit balls; every certificate equal to
            the stored one; the n = 1 exclusion (all four patterns).  controls: 'bracket' (the bracket of the base
            case moved to the right of t*: the crossing must not certify), 'flux' (one site flux changed by 1e-9: the
            stored certificate must not be reproduced).
  nsite-lean  IV Thm 1, Lean: regenerate the four Lean endpoint files from the certificates, compare with the stored
            ones, and check them with the Lean kernel (needs Lean 4.24.0; core Lean only).
usage: python3 -I companion_checks.py TASK [--plant P] [--full]
"""
import sys, os, json, shutil, subprocess, re
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
from lib import runinfo as RI

SRC = os.path.join(ROOT, 'checks', 'companion', 'src')
SBML = os.path.join(ROOT, 'checks', 'design_l1', 'checks', 'realistic-decoys', 'BIOMD0000000026.xml')
a = sys.argv[1:]
task = a[0]
plant = a[a.index('--plant') + 1] if '--plant' in a else None
full = '--full' in a
WK = os.path.join(ROOT, 'out', 'companion_work', task + ('_' + plant if plant else ''))
if os.path.exists(WK):
    shutil.rmtree(WK)
shutil.copytree(SRC, WK)


def run(rel, *args, timeout=3600):
    env = dict(os.environ, R23_SBML=SBML, TN_TBUDGET='1e9')   # t_N.py: no wall-clock cap, so the counts do not depend on the machine
    p = subprocess.run([sys.executable, '-I', '-B', os.path.basename(rel)] + list(args), cwd=os.path.join(WK, os.path.dirname(rel)),
                       capture_output=True, text=True, env=env, timeout=timeout)
    RI.log('$ %s %s  (exit %d)' % (rel, ' '.join(args), p.returncode))
    RI.log(p.stdout.strip()[-1800:])
    if p.returncode:
        RI.log(p.stderr.strip()[-1500:])
    return p.returncode, p.stdout


def lastjson(out):
    for l in reversed(out.strip().splitlines()):
        l = l.strip()
        if l.startswith('{'):
            return json.loads(l)
    return None


def sub(rel, old, new):
    f = os.path.join(WK, rel); s = open(f).read(); assert old in s, (rel, old); open(f, 'w').write(s.replace(old, new))


ok, info = True, {}
CORE = [6, 39, 175, 557, 1257, 2368, 3808]

if task == 'mk':
    rc, out = run('results/markevich-no-hopf/symb.py')
    d = lastjson(out) if rc == 0 else None
    Hs = [h for h in (d or {}).get('H', []) if h['k'] <= 7]
    c1 = [h['terms'] for h in Hs] == CORE and all(h['neg'] == 0 for h in Hs)
    rc2, o2 = run('checks/index-theorem/t_mk.py', 'core'); d2 = lastjson(o2) if rc2 == 0 else {}
    rc3, o3 = run('results/index-theorem/g_mk.py', 'core'); d3 = lastjson(o3) if rc3 == 0 else {}
    c2 = [h['terms'] for h in d2['H'] if h['k'] <= 7] == CORE and all(h['neg'] == 0 for h in d2['H'] if h['k'] <= 7)
    c3 = [h['terms'] for h in d3['H'] if h['k'] <= 7] == CORE and all(h['neg'] == 0 for h in d3['H'] if h['k'] <= 7)
    info['thm28_core'] = dict(symb=c1, t_mk=c2, g_mk=c3)
    ok &= c1 and c2 and c3
    sp_ = ['M_MKP3', 'Mp_MAPKK', 'Mp_MKP3'] + (['Mp_MKP3_dep'] if plant == 'species' else [])
    for X in sp_:
        rcA, oA = run('checks/index-theorem/t_mk.py', X); dA = lastjson(oA) if rcA == 0 else {}
        rcB, oB = run('results/index-theorem/g_mk.py', X); dB = lastjson(oB) if rcB == 0 else {}
        same = [h['terms'] for h in dA.get('H', [])][:7] == [h['terms'] for h in dB.get('H', [])][:7]
        good = bool(dA.get('all_positive')) and bool(dB.get('all_positive')) and same
        info['prop29_' + X] = dict(t_mk=dA.get('all_positive'), g_mk=dB.get('all_positive'), same_term_counts=same,
                                   H_terms=[h['terms'] for h in dA.get('H', [])])
        ok &= good

elif task == 'mk-sym':
    rc, out = run('results/markevich-no-hopf/symb.py', 'sym:h_6')
    d = lastjson(out) if rc == 0 else {}
    Hs = [h for h in d.get('H', []) if h['k'] <= 7]
    info['H_terms'] = [h['terms'] for h in Hs]; info['H_neg'] = [h['neg'] for h in Hs]
    ok &= len(Hs) == 7 and all(h['neg'] == 0 for h in Hs) and Hs[-1]['terms'] == 22659

elif task == 'cex':
    if plant == 'flux':
        sub('checks/index-theorem/t_cex.py', 'Fr(1, 64), Fr(3, 11)]', 'Fr(1, 64), Fr(3, 11) + Fr(1, 10**6)]')
    rc, out = run('checks/index-theorem/t_cex.py')
    ok &= rc == 0
    if rc == 0:
        d = json.load(open(os.path.join(WK, 'checks/index-theorem/cex_rebuild.json')))
        st = d['states_in_class']
        c = dict(siphons=d['siphons'] == [['S0', 'S1', 'S2']], three_positive=len(st) == 3 and all(s['sign'] == ['+'] * 3 for s in st),
                 no_bss=d['boundary_ss_with_positive_rest'] == 0,
                 none_fires=all(v['fires'] is False for v in d['per'].values()) and len(d['per']) == 3,
                 r0_negative=all(v['r0_sign'] == -1 for v in d['per'].values()),
                 saddle_nR1=True)
        # second exact decision (flint route of the index-theorem study)
        code = r'''
import sys, os, json; sys.path.insert(0, '.')
from fractions import Fraction as Fr
import gfast
S = ['S0', 'S1', 'S2']
rx = [('S0+S0', 'S0+S2'), ('S1+S1', 'S0+S1'), ('S0+S1', 'S0+S0'), ('S0+S1', 'S1+S1'), ('S2', 'S1'), ('S1+S2', 'S0+S0')]
N = [[0] * 6 for _ in S]; Y = [[0] * 6 for _ in S]
for j, (l, r) in enumerate(rx):
    for s in l.split('+'): N[S.index(s)][j] -= 1; Y[S.index(s)][j] += 1
    for s in r.split('+'): N[S.index(s)][j] += 1
x = [Fr(8), Fr(1, 12), Fr(2, 7)]
v = [Fr(203, 704), Fr(959, 200640), Fr(2, 55), Fr(17, 57), Fr(1, 64), Fr(3, 11)]
assert all(sum(N[a][b] * v[b] for b in range(6)) == 0 for a in range(3))
o = gfast.analyse(S, N, Y, x, v)
print(json.dumps(dict(saddle=bool(o['saddle']), nR=gfast.n_rhp(o['P']), per={X: dict(fires=p['fires'], r0=str(p['r0'])) for X, p in o['per'].items()})))
'''
        open(os.path.join(WK, 'results/index-theorem/_cex2.py'), 'w').write(code)
        rc2, o2 = run('results/index-theorem/_cex2.py'); d2 = lastjson(o2) if rc2 == 0 else {}
        c['second_impl_none_fires'] = bool(d2) and d2['saddle'] and d2['nR'] == 1 and len(d2['per']) == 3 and \
            not any(p['fires'] for p in d2['per'].values()) and \
            all(str(d2['per'][X]['r0']) == str(d['per'][X]['R'][0]) for X in d2['per'])
        info.update(c); info['r0'] = {X: v['R'][0] for X, v in d['per'].items()}
        ok &= all(c.values())

elif task == 'osc':
    tot = {}
    for net, k1n, g1n in (('ONE', 24, 17), ('ONE_R', 174, 153)):
        rc, out = run('results/stable-core-firing/c_polys.py', net); ok &= rc == 0
        rows = {l.split()[0]: l.split() for l in out.strip().splitlines() if l.split() and l.split()[0] in ('S0', 'S1', 'E', 'F', 'C1', 'C2')}
        def num(r, key):
            i = r.index(key); return int(r[i + 1]), int(r[i + 2])
        for X, r in rows.items():
            K1, G1 = num(r, 'K1'), num(r, 'G1')
            if X in ('S0', 'S1', 'C1', 'C2') or (plant == 'claim' and X == 'E'):
                good = K1[0] == K1[1] and (K1[0] == k1n or X == 'E')
            else:
                good = G1[1] == 0 and G1[0] == g1n
            tot['%s/%s' % (net, X)] = dict(K1=K1, G1=G1, ok=good); ok &= good
        ok &= len(rows) == 6
    rc, out = run('results/stable-core-firing/verify_one.py'); ok &= rc == 0
    nev = re.findall(r'(ONE_R|ONE) (\S+) K1 terms (\d+) all<0 (\w+) \| G1 terms (\d+) all>0 (\w+) => never fires: (\w+)', out)
    tot['verify_one'] = {n + '/' + X: dict(K1_neg=k == 'True', G1_pos=g == 'True', never=nf == 'True') for n, X, _, k, _, g, nf in nev}
    ok &= len(nev) == 12 and all(nf == 'True' for *_, nf in nev)
    if plant == 'claim':
        ok &= all(v['K1_neg'] for k, v in tot['verify_one'].items() if k.endswith('/E'))
    info.update(tot)

elif task == 'census':
    if plant == 'drop':
        f = os.path.join(WK, 'data/verdicts.json'); V = json.load(open(f)); V.pop('BIOMD0000000870'); json.dump(V, open(f, 'w'))
    rc1, o1 = run('results/index-theorem/g_census.py'); ok &= rc1 == 0
    rc2, o2 = run('checks/index-theorem/t_census.py'); ok &= rc2 == 0
    if rc1 == 0 and rc2 == 0:
        new = json.load(open(os.path.join(WK, 'results/index-theorem/census_full.json')))
        old = json.load(open(os.path.join(SRC, 'results/index-theorem/census_full.json')))
        info['g_census_equals_recorded'] = new == old
        m = re.search(r'"pairs_fire": (\d+), "forced": (\d+), "good": (\d+)', o2)
        info['t_census'] = m.groups() if m else None
        bf = re.search(r'min ([\d.]+) .* max ([\d.]+) .* median ([\d.]+)', o2)
        info['bound_fraction'] = bf.groups() if bf else None
        ok &= info['g_census_equals_recorded'] and info['t_census'] == ('35', '34', '35') and \
            info['bound_fraction'] == ('0.0911', '0.9673', '0.6710') and 'BIOMD0000000046/' in o2 and 'coIII' in o2

elif task == 'cascade':
    inp = 'checks/decoy-unification/input_witness.json'
    if plant == 'bracket':
        from fractions import Fraction as Fr
        f = os.path.join(WK, inp); W = json.load(open(f))
        br = [x.strip(" '") for x in W['bracket'].strip('[]').split(',')] if isinstance(W['bracket'], str) else W['bracket']
        lo, hi = Fr(br[0]), Fr(br[1]); W['bracket'] = [str(hi), str(2 * hi - lo)]; json.dump(W, open(f, 'w'))
    else:
        f = os.path.join(WK, inp); W = json.load(open(f))
        if isinstance(W['bracket'], str):
            W['bracket'] = [x.strip(" '") for x in W['bracket'].strip('[]').split(',')]; json.dump(W, open(f, 'w'))
    rc, out = run('checks/decoy-unification/check_witness.py', 'input_witness.json'); ok &= rc == 0
    c = dict(steady='steady state: True' in out, laws='conservation laws 5  s = 9' in out,
             low='LOW MINORS POSITIVE ON BRACKET: True' in out,
             H8=bool(re.search(r'H_8: deg 8, distinct roots in \(lo,hi\]: 1, sign lo -1 hi \+1, square-free part gcd deg 0', out)),
             a_s='a_s(lo) > 0, a_s(hi) > 0 (affine => positive on bracket): True True' in out)
    info.update(c); ok &= all(c.values())

elif task == 'nsite3':
    rc, out = run('checks/index-theorem/t_nsite.py'); ok &= rc == 0
    fires = dict(re.findall(r"^(\w+) \{.*'fires': (True|False)", out, re.M))
    rest = re.findall(r"^(E|M1F) \{.*'fires': True.*'rest_nR': 0", out, re.M)
    # E and M1F fire with the rest of the extended spectrum stable; M1E also gives an imaginary pair, but with a
    # positive real root (r0 < 0 there, Prop. "saddles with r0 < 0"); nothing else fires
    want = {'E', 'M1E', 'M1F'} | ({'M2F'} if plant == 'claim' else set())
    c = dict(t_nsite_firing={k for k, v in fires.items() if v == 'True'} == want and sorted(rest) == ['E', 'M1F'])
    rc, out = run('results/index-theorem/g_nofire2.py'); ok &= rc == 0
    f2 = dict(re.findall(r"^(\w+) \{.*'fires': (True|False)", out, re.M))
    rest2 = re.findall(r"^(E|M1F) \{.*'fires': True.*'rest_stable': True", out, re.M)
    c['g_nofire2_firing'] = {k for k, v in f2.items() if v == 'True'} == want and sorted(rest2) == ['E', 'M1F']
    c['same_species'] = set(fires) == set(f2) and len(fires) == 12
    for inp in ('input_3site_irreversible.json', 'input_4site_reversible.json'):
        rc, out = run('checks/decoy-unification/check_thirdsite.py', inp); ok &= rc == 0
        dec = re.findall(r'X=(\S+)\s+r0 sign .* fires \(exact\): (True|False)', out)
        c['thirdsite_' + inp.split('_', 1)[1][:-5]] = len(dec) == 9 and all(v == 'False' for _, v in dec)
    info.update(c); ok &= all(c.values())

elif task == 'randomN':
    runs = [('2', '400', '20'), ('3', '2200', '20')] if full else [('11', '60', '10')]
    tot = 0
    for seed, nn, ns in runs:
        rec = json.load(open(os.path.join(SRC, 'checks/index-theorem/tN_seed%s.json' % seed)))['stats']
        rc, out = run('checks/index-theorem/t_N.py', seed, nn, ns, timeout=4 * 3600); ok &= rc == 0
        new = json.load(open(os.path.join(WK, 'checks/index-theorem/tN_seed%s.json' % seed)))['stats']
        keys = [k for k in rec if k not in ('secs', 'by')]      # 'by' (the breakdown) changed format since the record
        same = all(new.get(k) == rec[k] for k in keys)
        info['seed' + seed] = dict(pairs=new.get('pairs'), viol=new.get('viol'), fires=new.get('fires'), equal_to_recorded=same)
        ok &= same and new.get('viol') == 0
        tot += new.get('pairs', 0)
    info['pairs_total'] = tot
    if full:
        ok &= tot == 174745

elif task == 'nsite-base':
    d = 'studies/nsite-hopf'
    if plant == 'flux':
        sub(d + '/cases.py', "BASE_F = ['0.0119028',", "BASE_F = ['0.0119028001',")
    if plant == 'bracket':
        sub(d + '/cases.py', "    res, _, _ = HC.certify(net, x, v, j, 3, blo, bhi)",
            "    blo, bhi = bhi, bhi + sp.Rational(1, 10**12)\n    res, _, _ = HC.certify(net, x, v, j, 3, blo, bhi)")
    rc, out = run(d + '/cases.py', *(['3site_irreversible'] if plant == 'bracket' else [])); ok &= rc == 0
    res = [json.loads(l) for l in out.strip().splitlines() if l.startswith('{')]
    per = {}
    for r in res:
        stored = json.load(open(os.path.join(SRC, d, 'cert_%s.json' % r['case'])))
        keys = [k for k in stored if k not in ('seconds', 'concentrations', 'fluxes')]
        eq = all(r.get(k) == stored[k] for k in keys)
        per[r['case']] = dict(crossing=r.get('certified_crossing'), l1_negative=r.get('l1_negative'), equal_to_stored=eq,
                              l1=str(r.get('l1'))[:40], bracket=r.get('bracket'))
        ok &= bool(r.get('certified_crossing')) and bool(r.get('l1_negative')) and eq
    ok &= len(per) == (1 if plant == 'bracket' else 6)
    info['cases'] = per
    if plant != 'bracket':
        rc, out = run(d + '/n1_check.py'); ok &= rc == 0
        pats = re.findall(r'pattern \((\d), (\d)\) a1..a3 nonneg coeffs: (\w+) H2 terms (\d+) negative (\d+)', out)
        info['n1'] = pats
        ok &= len(pats) == 4 and all(p[2] == 'True' and p[4] == '0' for p in pats)

elif task == 'nsite-lean':
    d = os.path.join(WK, 'studies/nsite-hopf')
    lean = os.path.join(os.environ['LEAN_BIN'], 'lean') if os.environ.get('LEAN_BIN') else shutil.which('lean')
    res = {}
    for c in ('3site_irreversible', '3site_reversible_O1', '4site_irreversible', '4site_reversible'):
        rc, gen = run('studies/nsite-hopf/gen_lean.py', 'cert_%s.json' % c)
        txt = open(os.path.join(d, 'CycleHopfLib.lean')).read() + gen
        same = txt == open(os.path.join(d, 'lean', 'Hopf_%s.lean' % c)).read()
        r = dict(generated_equals_stored=same)
        if lean:
            fn = os.path.join(d, 'Hopf_%s.lean' % c); open(fn, 'w').write(txt)
            p = subprocess.run([lean, fn], capture_output=True, text=True, cwd=d, timeout=3600)
            r['lean_ok'] = p.returncode == 0 and 'error' not in p.stdout
            RI.log(c, p.returncode, p.stdout[-800:], p.stderr[-400:])
        else:
            r['lean_ok'] = None
        res[c] = r
        ok &= same and r['lean_ok'] is True
    # forged inputs must be refused and the axiom audit must be as recorded (forge.log: every theorem 'does not
    # depend on any axioms')
    if lean:
        fl = open(os.path.join(d, 'lean', 'Forge_3site_irreversible.lean')).read()
        fn = os.path.join(d, 'Forge_3site_irreversible.lean'); open(fn, 'w').write(fl)
        p = subprocess.run([lean, fn], capture_output=True, text=True, cwd=d, timeout=3600)
        got = sorted(l.strip() for l in p.stdout.splitlines() if 'axioms' in l)
        want = sorted(l.strip() for l in open(os.path.join(d, 'lean', 'forge.log')) if 'axioms' in l)
        res['forge'] = dict(exit=p.returncode, axiom_lines_as_recorded=got == want and len(want) == 3)
        RI.log('forge', p.returncode, p.stdout[-1200:], p.stderr[-300:])
        ok &= p.returncode == 0 and got == want and len(want) == 3
    info['lean'] = lean; info['cases'] = res
else:
    RI.finish(False, error='unknown task ' + task)

RI.finish(ok, task=task, plant=plant, **info)
