"""Theorem relax (decoy on MpE in Example main): hypotheses (G3)-(G5) and the enclosure of T0, and the singular-limit
data of the critical set.  Two independent computations:
  checks/relax/cert_manifold.py (exact resultants and real-root isolation, 2D Krawczyk enclosures of both folds, Arb
      balls): exactly two folds, both regular jump points (a6 = 0, a5 > 0, the other five eigenvalues stable,
      w.f_u != 0, w.D2f(v,v) != 0), a6 vanishes on S only at the folds, the slow flow g vanishes only on the middle arc,
      and along each outer arc (covered by NBOX overlapping boxes with an interval-Newton enclosure of the branch) the
      Lienard-Chipart conditions hold and the sign of g is certified; T0 = int du/g over the boxes;
  checks/relax/indep_H.py (other elimination order, exact Sturm counts): S is a graph over xi = [MpE] in (0, 3) with
      exactly two simple critical points of u, and the signs of du/dxi on the arcs (identity du/dxi = -p0/r0 checked
      in 50 digits; evidence only).
Then in balls: xi_i = 4 q_i E_i, the wedge ends xi_1 (16 - u1)/u1 and xi_2 (16 - u2)/u2 at Z = 16 (contain 1.4578 and
2.0786), the threshold Zmin = (xi2 - xi1)/(xi2/u2 - xi1/u1) (11.0379...), and T0.
  --nbox N   (default 20000, about 2.5 min; the paper's enclosure T0 in [82.4757, 82.5606] needs --nbox 80000, about
             3 min more).
Planted controls (must FAIL): --plant total: the substrate-minus-kinase total 21/4 of the certified model raised by
2^-20 (the certificate is then for another class; the fold values no longer match).  --plant gsign: the model is
right but the certificate is asked to prove a false statement, that the slow flow on the low arc has the sign of the
high arc (cert_manifold.py, CERT_PLANT=gsign); the box-by-box sign certification must refute it.
usage: python3 -I relax_cert.py [--nbox N] [--plant total|gsign]"""
import sys, os, json, subprocess
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
from lib import runinfo as RI
import flint
from flint import arb
flint.ctx.prec = 200
plant = sys.argv[sys.argv.index('--plant') + 1] if '--plant' in sys.argv else None
nbox = sys.argv[sys.argv.index('--nbox') + 1] if '--nbox' in sys.argv else '20000'
D = os.path.join(ROOT, 'checks', 'relax'); W = os.path.join(ROOT, 'out', 'relax' + ('_ctl' if plant else '')); os.makedirs(W, exist_ok=True)
ok = True
def check(name, cond):
    global ok
    ok = ok and bool(cond); RI.log(('PASS ' if cond else 'FAIL ') + name)
env = dict(os.environ, INDEP_EX='1', NBOX=nbox, CERT_PLANT=plant or '', CERT_OUT=os.path.join(W, 'cert_manifold.json'), INDEP_OUT=os.path.join(W, 'indep_H.json'))
src = D
if plant == 'total':
    import shutil
    src = os.path.join(W, 'src'); shutil.rmtree(src, ignore_errors=True); shutil.copytree(D, src)
    m = open(os.path.join(src, 'model.py')).read()
    assert "sp.Rational(21, 4)" in m
    open(os.path.join(src, 'model.py'), 'w').write(m.replace("sp.Rational(21, 4)", "(sp.Rational(21, 4) + sp.Rational(1, 1048576))", 1))
p = subprocess.run([sys.executable, '-I', os.path.join(src, 'cert_manifold.py')], env=env, capture_output=True, text=True)
RI.log('cert_manifold:', (p.stdout.strip().splitlines() or [''])[-1], p.stderr.strip()[-300:])
check('cert_manifold.py: CERTIFIED (exactly two regular folds, arcs, slow-flow signs, T0)', p.returncode == 0 and 'CERTIFIED' in p.stdout)
if ok:
    c = json.load(open(os.path.join(W, 'cert_manifold.json')))
    F = sorted(c['folds'], key=lambda f: float(arb(f['u']).mid()))
    u1, u2 = arb(F[0]['u']), arb(F[1]['u'])
    x1, x2 = 4 * arb(F[0]['q']) * arb(F[0]['E']), 4 * arb(F[1]['q']) * arb(F[1]['E'])
    RI.log('xi1', x1.str(12), 'u1', u1.str(12), 'xi2', x2.str(12), 'u2', u2.str(12))
    def inside_printed(bl, s_):
        # the ball lies in [s, s + one unit of the last printed digit): the printed digits are a correct truncation
        from fractions import Fraction as Fq
        f_ = Fq(s_); g_ = f_ + Fq(1, 10 ** len(s_.split('.')[1]))
        return bool(bl > arb(f_.numerator) / f_.denominator) and bool(bl < arb(g_.numerator) / g_.denominator)
    PR = (('xi1', x1, '1.0874138'), ('u1', u1, '6.8357553'), ('xi2', x2, '2.4684069'), ('u2', u2, '8.6857424'))
    check('fold values: the printed digits xi1 = 1.0874138..., u1 = 6.8357553..., xi2 = 2.4684069..., u2 = 8.6857424... are '
          'correct truncations of the enclosures', all(inside_printed(b_, s_) for _, b_, s_ in PR))
    lo, hi = x1 * (16 - u1) / u1, x2 * (16 - u2) / u2
    Zmin = (x2 - x1) / (x2 / u2 - x1 / u1)
    RI.log('wedge at Z = 16: (%s, %s); Zmin %s' % (lo.str(8), hi.str(8), Zmin.str(10)))
    check('(G5) at (16, 2): 1.4578 < xi1 (16-u1)/u1 < 1.4579, 2 < 2.0786 < xi2 (16-u2)/u2 < 2.0787, and Z = 16 > u2',
          bool(lo > arb('1.4578')) and bool(lo < arb('1.4579')) and bool(hi > arb('2.0786')) and bool(hi < arb('2.0787')) and bool(16 > u2))
    check('wedge non-empty exactly for Z > Zmin = 11.0379... (printed digits a correct truncation; Zmin > u2)',
          inside_printed(Zmin, '11.0379') and bool(Zmin > u2))
    check('wedge ends at Z = 16 are 1.45782... and 2.07864... (correct truncations)',
          inside_printed(lo, '1.45782') and inside_printed(hi, '2.07864'))
    g = [arb(f['g']) for f in F]
    check('slow flow at the folds: g(u1) < 0 < g(u2) (runs into both folds)', bool(g[0] < 0) and bool(g[1] > 0))
    T0 = c['T0']; RI.log('T0 in [%.7f, %.7f] (%s boxes)' % (T0['lower'], T0['upper'], nbox))
    check('T0 enclosure contains 82.518 and has width < 0.5', T0['lower'] < 82.518 < T0['upper'] and T0['upper'] - T0['lower'] < 0.5)
    if int(nbox) >= 80000:
        check('T0 in [82.4756, 82.5606] (the paper enclosure, outward rounded)', T0['lower'] >= 82.4756 and T0['upper'] <= 82.5606)
    p = subprocess.run([sys.executable, '-I', os.path.join(src, 'indep_H.py')], env=env, capture_output=True, text=True, cwd=W)
    ih = json.load(open(os.path.join(W, 'indep_H.json'))) if p.returncode == 0 else {}
    e1 = ih.get('1') or ih.get(1) or {}
    RI.log('indep_H ex 1:', {k: e1.get(k) for k in ('xi1', 'u1', 'xi2', 'u2', 'Zmin', 'signs', 'counts')})
    check('second derivation (indep_H.py): S a graph over (0, 3), two simple critical points at the same xi, du/dxi signs (-, +, -)',
          p.returncode == 0 and e1 and abs(float(e1['xi1']) - float(x1.mid())) < 1e-12 and abs(float(e1['xi2']) - float(x2.mid())) < 1e-12
          and e1['signs'] == [-1, 1, -1])
RI.finish(ok, nbox=int(nbox), plant=plant)
