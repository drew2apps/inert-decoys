"""Theorem 33(a) for DFC (decoys on ME or, by mirror symmetry, MppF never give a Hopf bifurcation): the pencil
Q_t = r + t*lambda*D (t >= 0), r, D of the decoy target X = ME (builder 1 with X = ME; variables c0, c1 and the h's,
hME absent).  Delta_k = Hurwitz determinants of Q_t (polynomials in t and the coordinates).
  quick : Delta1..Delta4 have no negative coefficient, nonzero t^0 parts, nonzero top t-parts (Delta3: t^3; Delta4: t^4).
  --d5  : also Delta5 (1,167,389 terms, 30,388 negative; about 1 min, 0.8 GB).
  --region (full, about 3 GB, 15 min): Delta5 under the chart of {r6 > 0},
          hMpp = (hE hM + tau)/g, hMppF = (g K + z)/(g hMp tau), g = hE + hM, multiplied by g^5 (g hMp tau)^5,
          one t-degree slice at a time; every slice has no negative coefficient (expected 13,550,503 terms in all)
          and agrees with direct evaluation at 3 random points mod p.
Planted control --plant flip: the t^0 part of Delta4 with one coefficient negated must be reported negative.
"""
import sys, os, random, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
import flint
from lib import builder, runinfo as RI
from lib.polyeval import eval_flint_points_mod
plant = sys.argv[sys.argv.index('--plant') + 1] if '--plant' in sys.argv else None
region = '--region' in sys.argv
ctx0, names, r0, D0 = builder.build('DFC', X='ME')
V = names + ['t']
ctx = flint.fmpz_mpoly_ctx.get(tuple(V), 'lex')
lift = lambda p: ctx.from_dict({tuple(int(x) for x in e) + (0,): int(c) for e, c in p.to_dict().items()})
r = [lift(p) for p in r0]; D = [lift(p) for p in D0] + [ctx.from_dict({})]
t = ctx.gens()[-1]; zero = ctx.from_dict({}); one = zero + 1
q = [r[i] + t * D[i + 1] for i in range(7)]          # coefficient of lambda^(6-i) in Q_t


def H(k):
    return [[q[2 * j - i] if 0 <= 2 * j - i <= 6 else zero for j in range(1, k + 1)] for i in range(1, k + 1)]


def det(M):          # Bareiss, fraction free (exact divisions)
    k = len(M)
    if k == 1:
        return M[0][0]
    M = [row[:] for row in M]; prev = one
    for kk in range(k - 1):
        if M[kk][kk] == 0:
            for rr in range(kk + 1, k):
                if M[rr][kk] != 0:
                    M[kk], M[rr] = M[rr], M[kk]; prev = -prev; break
            else:
                return zero
        for i in range(kk + 1, k):
            for j in range(kk + 1, k):
                num = M[i][j] * M[kk][kk] - M[i][kk] * M[kk][j]
                M[i][j] = num // prev if kk > 0 else num
        prev = M[kk][kk]
    return M[k - 1][k - 1]


def minor(M, ri, ci):
    return [[M[i][j] for j in range(len(M)) if j != ci] for i in range(len(M)) if i != ri]


it = len(V) - 1
EXP = {1: (21, 0), 2: (626, 0), 3: (14085, 0), 4: (184279, 0), 5: (1167389, 30388)}
ok = True; info = {}
Dl = {}
for k in ((1, 2, 3, 4, 5) if ('--d5' in sys.argv or region) else (1, 2, 3, 4)):
    if k == 4:
        M4 = H(4); X = zero
        for i in range(4):
            if M4[i][3] != 0:
                X += (-1) ** (i + 3) * M4[i][3] * det(minor(M4, i, 3))
    elif k == 5:
        M5 = H(5); X = q[5] * Dl[4] - q[6] * det(minor(M5, 3, 4))
    else:
        X = det(H(k))
    if plant == 'flip' and k == 4:       # negate one coefficient of the t^0 part
        j = next(i for i in range(len(X)) if int(X.monomial(i)[it]) == 0)
        m0 = tuple(int(e) for e in X.monomial(j)); X = X - 2 * ctx.from_dict({m0: int(X.coefficient(j))})
    Dl[k] = X
    cs = X.coeffs(); neg = sum(1 for c in cs if c < 0)
    tdeg = [int(m[it]) for m in X.monoms()]; tmax = max(tdeg)
    t0n = sum(1 for e in tdeg if e == 0); ttop = sum(1 for e in tdeg if e == tmax)
    good = (len(cs), neg) == EXP[k] and t0n > 0 and ttop > 0 and (k >= 5 or tmax == k)
    ok &= good
    info['Delta%d' % k] = [len(cs), neg, t0n, ttop]
    RI.log('Delta%d: terms %d negative %d; t-degree 0..%d; t^0 part %d terms; top part %d terms %s' % (k, len(cs), neg, tmax, t0n, ttop, '' if good else '<-- FAIL'))
if region:
    T = Dl[5]
    iMpp, iMppF = V.index('hMpp'), V.index('hMppF')
    degs = T.degrees(); assert int(degs[iMpp]) <= 5 and int(degs[iMppF]) <= 5
    rest = [v for v in V if v not in ('hMpp', 'hMppF', 't')]
    W = rest + ['tau', 'z']
    cw = flint.fmpz_mpoly_ctx.get(tuple(W), 'lex'); g_ = dict(zip(W, cw.gens()))
    hM, hMp, hE, hF, tau, z = g_['hM'], g_['hMp'], g_['hE'], g_['hF'], g_['tau'], g_['z']
    g = hE + hM; A = hE * hM + tau
    Kg = hE * hF * hM * hMp * g + A * (hE * hF * hM + hE * hF * hMp + hE * hM * hMp + hF * hM * hMp)
    Bf = Kg + z; C = g * hMp * tau
    Vh = rest + ['hMpp', 'X0', 'hMppF', 'Y0']
    ch = flint.fmpz_mpoly_ctx.get(tuple(Vh), 'lex')
    imgs = [g_[v] for v in rest] + [A, g, Bf, C]
    irest = [V.index(v) for v in rest]
    slices = {}
    for m, c in T.to_dict().items():
        i, k = int(m[iMpp]), int(m[iMppF])
        slices.setdefault(int(m[it]), {})[tuple(int(m[j]) for j in irest) + (i, 5 - i, k, 5 - k)] = int(c)
    del T, Dl
    P = 2 ** 61 - 1; tot = 0; totneg = 0
    for td in sorted(slices):
        acc = ch.from_dict(slices[td]).compose(*imgs, ctx=cw)
        neg = sum(1 for c in acc.coeffs() if c < 0)
        rng = random.Random(td); pts = []
        for _ in range(3):
            w = {x: rng.randrange(1, P) for x in W}; pts.append(w)
        vals = eval_flint_points_mod(acc, [([w[x] for x in W], P) for w in pts])
        good = neg == 0
        for w, val in zip(pts, vals):
            inv = lambda a: pow(a % P, P - 2, P)
            gv = (w['hE'] + w['hM']) % P; hMppv = (w['hE'] * w['hM'] + w['tau']) * inv(gv) % P
            Kv = (w['hE'] * w['hF'] * w['hM'] * w['hMp'] + hMppv * (w['hE'] * w['hF'] * w['hM'] + w['hE'] * w['hF'] * w['hMp'] + w['hE'] * w['hM'] * w['hMp'] + w['hF'] * w['hM'] * w['hMp'])) % P
            hMppFv = (gv * Kv + w['z']) * inv(gv * w['hMp'] * w['tau']) % P
            full = {**{x: w[x] for x in rest}, 'hMpp': hMppv, 'hMppF': hMppFv}
            lhs = 0
            for m, c in slices[td].items():
                tm = c % P
                for x, e in zip(rest, m[:len(rest)]):
                    if e: tm = tm * pow(full[x], e, P) % P
                tm = tm * pow(hMppv, m[-4], P) * pow(hMppFv, m[-2], P) % P
                lhs = (lhs + tm) % P
            lhs = lhs * pow(gv, 5, P) * pow(gv * w['hMp'] * w['tau'], 5, P) % P
            good &= lhs == val
        tot += len(acc); totneg += neg; ok &= good
        RI.log('t^%d: image %d terms, %d negative, point check %s' % (td, len(acc), neg, good))
        del acc
    ok &= tot == 13550503 and totneg == 0
    info['region_image_terms'] = tot
RI.finish(ok, region=region, plant=plant, **info)
