"""Chart images checked by the standard-library checker (lib/zero_trust_check.py).

  gen NAME OUTFILE : write the chart image (canonical text: 'vars', 'terms', one line 'exponents coefficient' per term,
                     sorted) using builder 1 and python-flint.  This step is not trusted by the checker.
  check NAME       : gen into out/tmp/, then run the standard-library checker: no negative coefficient, the SHA-256
                     of the image equals the recorded one (expected/chart_images.json), and the identity
                     image(t) = prod den^deg * TARGET(chart(t)) at 3 random integer points, TARGET recomputed by the
                     checker itself from its own copy of the reaction list (Berkowitz in exact rationals).
NAME: delta5_r_chart  (Delta5(r) > 0 where r6 > 0; "r is Hurwitz on R0")
      y_fold_chart_A, y_fold_chart_B  (Y > 0 at the folds of R0, the two region-chart cases)
Planted controls (check ... --plant P): coef (one coefficient +1), sign (one coefficient negated), drop (one term
removed), deg (wrong multiplier degree in the spec), den (wrong denominator in the spec).
"""
import sys, os, json, time, hashlib, random, subprocess
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
from lib import runinfo as RI


def gen(name, out):
    import flint
    from lib import builder
    ctx, names, r, D = builder.build('DFC')
    if name == 'delta5_r_chart':
        def hurwitz5(c):
            zero = ctx.from_dict({})
            def H(i, j):
                k = 2 * (j + 1) - (i + 1)
                return c[k] if 0 <= k <= 6 else zero
            def det(M):
                if len(M) == 1:
                    return M[0][0]
                acc = zero
                for j in range(len(M)):
                    if M[0][j] == 0:
                        continue
                    t = M[0][j] * det([row[:j] + row[j + 1:] for row in M[1:]])
                    acc = acc + t if j % 2 == 0 else acc - t
                return acc
            return det([[H(i, j) for j in range(5)] for i in range(5)])
        D5 = hurwitz5(r)
        RI.log('Delta5(r): %d terms, %d negative' % (len(D5), sum(1 for c in D5.coeffs() if c < 0)))
        names2 = [n if n != 'hMppF' else 'w' for n in names]
        ctx2 = flint.fmpz_mpoly_ctx.get(tuple(names2), 'lex'); G2 = dict(zip(names2, ctx2.gens()))
        C1 = G2['hE']*G2['hF']*G2['hME'] + 2*G2['hE']*G2['hME']*G2['hMpF'] + G2['hE']*G2['hMpE']*G2['hMpF'] + G2['hME']*G2['hMpE']*G2['hMpF']
        A0 = G2['hF']*G2['hMpE']*G2['hMpF']*(G2['hE'] + G2['hME'])
        iy = names.index('hMppF')
        by = {}
        for e, c in D5.to_dict().items():
            e2 = list(e); k = e2[iy]; e2[iy] = 0
            by.setdefault(k, {})[tuple(e2)] = c
        d = max(by); num = A0 + G2['w']; res = ctx2.from_dict(by[d]); cp = ctx2.from_dict({tuple([0] * len(names2)): 1})
        for k in range(d - 1, -1, -1):        # Horner: C1^d * D5((A0 + w)/C1)
            cp = cp * C1
            res = res * num + ctx2.from_dict(by.get(k, {})) * cp
        img, V = res, names2
    else:
        from lib import regchart as RC
        E = -D[6]
        N2 = RC.lift(E * (r[5] * r[5] - r[4] * r[6]) + r[6] * (r[5] * D[5] - r[6] * D[4]))
        degs = []
        img = RC.caseA(N2, degs) if name.endswith('_A') else RC.caseB(N2, degs)
        RI.log('chart degrees', degs)
        V = RC.NEW
    n = len(img); neg = 0
    with open(out, 'w') as f:            # terms in flint's (deterministic) lex order, streamed one at a time
        f.write('# chart image v1\n# claim: %s\nvars %s\nterms %d\n' % (name, ' '.join(V), n))
        for i in range(n):
            c = int(img.coefficient(i)); neg += c < 0
            f.write(' '.join(map(str, img.monomial(i))) + ' ' + str(c) + '\n')
    RI.log('image: %d terms, %d negative' % (n, neg))
    return n


def plant_file(img, spec, plant, tmp):
    lines = open(img).read().split('\n')
    hdr = sum(1 for l in lines if l.startswith('#') or l.startswith('vars') or l.startswith('terms'))
    head, body = lines[:hdr], [l for l in lines[hdr:] if l]
    i = random.Random(7).randrange(len(body))
    s = json.load(open(spec))
    if plant in ('coef', 'sign', 'drop'):
        p = body[i].split()
        if plant == 'coef':
            p[-1] = str(int(p[-1]) + 1); body[i] = ' '.join(p)
        elif plant == 'sign':
            p[-1] = str(-int(p[-1])); body[i] = ' '.join(p)
        else:
            body = body[:i] + body[i + 1:]
        head = [x if not x.startswith('terms') else 'terms %d' % len(body) for x in head]
        img = os.path.join(tmp, 'planted_image.txt')
        open(img, 'w').write('\n'.join(head + body) + '\n')
        s.pop('sha256', None)
    elif plant == 'deg':
        s['chain'][-1]['deg'] += 1
    elif plant == 'den':
        s['chain'][0]['den'] = s['chain'][0]['den'] + ' + 1'
    sp = os.path.join(tmp, 'planted.spec.json'); json.dump(s, open(sp, 'w'))
    return img, sp


if __name__ == '__main__':
    a = sys.argv[1:]
    if a[0] == 'gen':
        gen(a[1], a[2]); sys.exit(0)
    name = a[1]
    plant = a[a.index('--plant') + 1] if '--plant' in a else None
    tmp = os.path.join(ROOT, 'out', 'tmp'); os.makedirs(tmp, exist_ok=True)
    img = os.path.join(tmp, name + '_image.txt')
    exp = json.load(open(os.path.join(ROOT, 'expected', 'chart_images.json')))[name]
    spec = os.path.join(ROOT, 'certs', 'charts', name + '.spec.json')
    s = json.load(open(spec)); s['sha256'] = exp['sha256']
    spec2 = os.path.join(tmp, name + '.spec.json'); json.dump(s, open(spec2, 'w'))
    if not (os.path.exists(img) and hashlib.sha256(open(img, 'rb').read()).hexdigest() == exp['sha256']):
        gen(name, img)
    if plant:
        img, spec2 = plant_file(img, spec2, plant, tmp)
    p = subprocess.run([sys.executable, '-I', os.path.join(ROOT, 'lib', 'zero_trust_check.py'), spec2, img, '3'],
                       capture_output=True, text=True)
    print(p.stdout[-3000:], p.stderr[-2000:])
    last = [l for l in p.stdout.splitlines() if l.startswith('RESULT')]
    ok = p.returncode == 0 and last and last[-1].startswith('RESULT OK')
    info = json.loads(last[-1].split(' ', 2)[2]) if last and '{' in last[-1] else {}
    ok = bool(ok) and info.get('terms') == exp['terms'] and info.get('negative') == 0
    RI.finish(ok, chart=name, plant=plant, terms=info.get('terms'), negative=info.get('negative'))
