"""check `sign-lemmas-and-witnesses` H3: independent Python check of study `sign-lemmas-and-witnesses` witness certificates (parsed from the Lean source).
Network typed here (NINE / NINE_R + X + Z <-> XZ), compared with the certificate's N and Yt; exact char poly by flint;
own Routh test; own transversality via Q1. Usage: t_h3_wit.py Wit_NINE_MpE [more...]"""
import sys, os, re, ast
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_bt import charpoly, C, peval, stoich
from check_beyond import routh_stable, pdiv, pderiv, nz, jac, minor
D = '../../results/sign-lemmas-and-witnesses/witness/'
SP = ['M', 'Mp', 'Mpp', 'E', 'F', 'ME', 'MpE', 'MppF', 'MpF']
CORE = [('M+E', 'ME'), ('ME', 'Mp+E'), ('Mp+E', 'MpE'), ('MpE', 'Mpp+E'), ('Mpp+F', 'MppF'), ('MppF', 'Mp+F'), ('Mp+F', 'MpF'), ('MpF', 'M+F')]
REV = [('ME', 'M+E'), ('MpE', 'Mp+E'), ('MppF', 'Mpp+F'), ('MpF', 'Mp+F')]
for name in sys.argv[1:]:
    src = open(D + name + '.lean').read()
    f = {k: ast.literal_eval(v) for k, v in re.findall(r'\n  (\w+) := (.+)', src)}
    net = 'NINE_R' if 'NINER' in name else 'NINE'; X = name.split('_')[-1]
    sp = SP + ['Z', X + 'Z']; rx = CORE + (REV if net == 'NINE_R' else []) + [(X + '+Z', X + 'Z'), (X + 'Z', X + '+Z')]
    N, Y = stoich(sp, rx); n = len(sp)
    same_N = sorted(zip(*N)) == sorted(zip(*f['N'])); same_Y = sorted(map(tuple, T if False else zip(*Y))) == sorted(map(tuple, f['Yt']))
    # reaction-by-reaction: certificate columns as (reactant, net) pairs must equal ours as multisets
    ours = sorted(zip(map(tuple, zip(*Y)), map(tuple, zip(*N)))); theirs = sorted(zip(map(tuple, f['Yt']), map(tuple, zip(*f['N']))))
    v = [Fr(a, f['L1']) for a in f['FL']]; x = [Fr(a, f['L2']) for a in f['XA']]
    Nc = f['N']; Yc = [list(c) for c in zip(*f['Yt'])]
    steady = all(sum(Nc[i][r] * v[r] for r in range(len(v))) == 0 for i in range(n))
    J = jac(Nc, Yc, v, x); chi = charpoly(J); c = nz(chi); w = Fr(f['wn'], f['wd'])
    g, rem = pdiv(chi[c:], [w * w, Fr(0), Fr(1)])
    Gc = [Fr(e) for e in f['G']]; ratio = Gc[-1] / g[-1]
    i = sp.index(X); keep = [j for j in range(n) if j not in (i, n - 2, n - 1)]
    rX = charpoly([[J[a][b] for b in keep] for a in keep])
    F = chi[1:]; tr = C(0, w) * peval(rX, C(0, w)) / peval(pderiv(F), C(0, w))   # -dlam/dalpha (Q1)
    print(name, 'reactions match ours:', ours == theirs, '| steady:', steady, '| zero mult', c, '| (l^2+w^2) divides:', all(e == 0 for e in rem),
          '| G proportional to cert G:', all(a * ratio == b for a, b in zip(g, Gc)), ratio > 0, '| rest Routh-stable:', routh_stable(g),
          '| Re dlam/dalpha sign:', '-' if tr.r > 0 else '+' if tr.r < 0 else '0')
