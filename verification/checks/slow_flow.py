"""(C2), (C3) and the landing proposition: steady-state structure of the layer families, folds, fold signs of the
decoy flux, full equilibria and absorbing ranges, at the paper's rate constants.

Primary derivation (checks/slowflow/primary, parametrisation r = E/F): exact resultants and discriminants (sympy,
flint), root isolation and rigorous ball arithmetic (Arb); every sign is certified or the run aborts; plus the four
planted errors of controls.py (corrupted cofactor, perturbed polynomial, shifted fold, straddling ball), each of which
must be rejected.  Independent derivation (checks/slowflow/independent, parametrisation by free F): its own
elimination, Jacobian and absorbing ranges.
Each script's JSON output (timings removed) must equal the recorded output in expected/slowflow/.
Planted control --plant rate: the primary model with k2 = 1/5 instead of 1/4 (must FAIL).
"""
import sys, os, json, subprocess
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
from lib import runinfo as RI
plant = sys.argv[sys.argv.index('--plant') + 1] if '--plant' in sys.argv else None
D = os.path.join(ROOT, 'checks', 'slowflow')
OUT = os.path.join(ROOT, 'out', 'slowflow'); os.makedirs(OUT, exist_ok=True)
for f in os.listdir(OUT):
    os.remove(os.path.join(OUT, f))
STEPS = [('primary/ss_alg_r2.py',), ('primary/ss_cert_r.py',), ('primary/ss_us.py',), ('primary/controls.py',),
         ('primary/ss_alg_r2_mppf.py',), ('primary/ss_cert_r_mppf.py',),
         ('independent/ss_family.py', 'ME'), ('independent/ss_family.py', 'MppF'),
         ('independent/jac.py', 'ME'), ('independent/jac.py', 'MppF'), ('independent/absorb.py',)]
env = dict(os.environ)
if plant == 'rate':
    env['SLOWFLOW_PLANT'] = 'rate'
ok = True
for st in STEPS:
    p = subprocess.run([sys.executable, '-I', os.path.join(D, st[0])] + list(st[1:]), capture_output=True, text=True, env=env)
    good = p.returncode == 0
    ok &= good
    RI.log('%-32s %s' % (' '.join(st), 'ok' if good else 'FAILED: ' + p.stderr.strip()[-300:]))
    if not good:
        break
ctl = json.load(open(os.path.join(OUT, 'controls.json'))) if os.path.exists(os.path.join(OUT, 'controls.json')) else {}
ctl_ok = bool(ctl) and all(ctl[k] for k in ('corrupted_cofactor_identity_rejected', 'perturbed_Q_critical_set_differs',
                                            'shifted_fold_rejected', 'sgn_refuses_straddling_ball'))
RI.log('four planted algebraic errors rejected:', ctl_ok)
ok &= ctl_ok


def strip(x):
    if isinstance(x, dict):
        return {k: strip(v) for k, v in x.items() if k not in ('time_s', 'seconds')}
    if isinstance(x, list):
        return [strip(v) for v in x]
    return x


same = 0; diff = []
for f in sorted(os.listdir(os.path.join(ROOT, 'expected', 'slowflow'))):
    a = os.path.join(OUT, f)
    if not os.path.exists(a):
        diff.append(f); continue
    if strip(json.load(open(a))) == strip(json.load(open(os.path.join(ROOT, 'expected', 'slowflow', f)))):
        same += 1
    else:
        diff.append(f)
RI.log('outputs equal to the recorded ones: %d; different or missing: %s' % (same, diff))
ok &= not diff
c = json.load(open(os.path.join(OUT, 'ss_cert_r.json'))) if os.path.exists(os.path.join(OUT, 'ss_cert_r.json')) else {}
RI.finish(ok, outputs_equal=same, outputs_differ=diff, u1=str(c.get('u1', ''))[:30], u2=str(c.get('u2', ''))[:30], plant=plant)
