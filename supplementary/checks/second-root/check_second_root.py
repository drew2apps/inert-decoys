#!/usr/bin/env python3
"""Checks for Lemma "The second root of A" (paper 2, Section B.4, Lemma B.5). Needs python-flint and mpmath.

  python3 check_second_root.py                      polynomials built here from the reaction list, and the numerical test
  python3 check_second_root.py --package DIR        also with the builder of the verification package
                                                    (DIR is the folder that contains lib/builder.py)

1. The polynomials (a), (b), (c) of the lemma and D1, D2, D3, l1, r1 r2 - r3 have no negative coefficient, for DFC and
   DFC_R. Control: (c) with the constant 4 replaced by 6 has negative coefficients in DFC_R.
2. Step 2 of the proof uses only real numbers r_i, D_i, h > 0 that satisfy (a), (b), (c), D(x) < 0 <= A(x) and x beyond
   the vertex of Delta_o. Random rational numbers of this kind, unrelated to any network, are tried in exact arithmetic
   and S(x) > 0 is checked. (Inside R0 no state with alpha2 < delta2 is known, so states of the network do not
   exercise this step.) Control: without (c), S(x) <= 0 occurs. This test takes D(x) < 0 as given; the proof derives it.
3. Random rational states of DFC_R (not a proof; 60-digit root finding): the statements of Step 1 along the ray (the
   roots of A_h stay real and distinct, alpha1(h) < delta2, alpha2(h) moves monotonically from delta2 towards tau2), and, at
   the states in R0, that every positive root of S has Xi < 0, the conclusion of Proposition 4.9.
"""
import argparse, random, sys, time
from fractions import Fraction as F
import flint

FAIL = []
EXPECT = {"DFC": (446, 1907, 1658), "DFC_R": (11370, 57525, 82667)}


def signs(p):
    return len(p), sum(1 for c in p.coeffs() if c < 0)


def coefficients(net, r, D, who):
    r1, r2, r3, r4, r5 = r[1:6]
    D1, D2, D3, D4, D5 = D[1:6]
    l1, l0 = D3 * r1 - D1 * r3, D5 * r1 - D1 * r5
    head = D2 * D3 * D3 + 2 * (l1 - D4) * D3 * D1
    main = [("(a) D3^2 - 4 D1 D5", D3 * D3 - 4 * D1 * D5),
            ("(b) D3(r1r2-r3) - 2 D1(r1r4-r5)", D3 * (r1 * r2 - r3) - 2 * D1 * (r1 * r4 - r5)),
            ("(c) 4 D1^2 phi(x_o)", head - 4 * l0 * D1 * D1)]
    rest = [("D1", D1), ("D2", D2), ("D3", D3), ("l1", l1), ("r1r2-r3", r1 * r2 - r3)]
    for i, (name, p) in enumerate(main + rest):
        n, neg = signs(p)
        ok = n > 0 and neg == 0 and (i > 2 or n == EXPECT[net][i])
        print("  %-6s %-10s %-34s %6d terms, %d negative  %s" % (net, who, name, n, neg, "ok" if ok else "FAIL"))
        if not ok:
            FAIL.append((net, who, name))
    if net == "DFC_R":
        n, neg = signs(head - 6 * l0 * D1 * D1)
        print("  control: (c) with 6 instead of 4: %d negative  %s" % (neg, "ok" if neg else "FAIL"))
        if not neg:
            FAIL.append((net, who, "control"))


def build(net):
    """Coefficients of the characteristic polynomial, split as r + h_M D, from the reaction list (Berkowitz)."""
    names = ["M", "Mp", "Mpp", "E", "F", "ME", "MpE", "MppF", "MpF"]
    steps = [("M", "E", "ME", "Mp"), ("Mp", "E", "MpE", "Mpp"), ("Mpp", "F", "MppF", "Mp"), ("Mp", "F", "MpF", "M")]
    var = ["c0", "c1", "u1", "u2", "u3", "u4"] + ["h" + n for n in names]
    ctx = flint.fmpz_mpoly_ctx.get(tuple(var), "deglex")
    g = dict(zip(var, ctx.gens()))
    zero, one = ctx.from_dict({}), ctx.from_dict({(0,) * len(var): 1})
    ix = {n: i for i, n in enumerate(names)}
    J = [[zero] * 9 for _ in range(9)]

    def reaction(left, right, flux):
        for s in left:
            for q, sign in [(a, -1) for a in left] + [(a, 1) for a in right]:
                J[ix[q]][ix[s]] = J[ix[q]][ix[s]] + sign * flux * g["h" + s]

    for (S, En, Cx, Pd), c, i in zip(steps, (g["c0"], g["c1"], g["c1"], g["c0"]), range(1, 5)):
        u = g["u%d" % i] if net == "DFC_R" else zero
        reaction([S, En], [Cx], c + u)
        reaction([Cx], [S, En], u)
        reaction([Cx], [Pd, En], c)
    P = [one, -J[0][0]]
    for k in range(1, 9):
        v, q = [J[i][k] for i in range(k)], [one, -J[k][k]]
        for _ in range(k):
            q.append(-sum((a * b for a, b in zip(J[k][:k], v)), zero))
            v = [sum((J[i][l] * v[l] for l in range(k)), zero) for i in range(k)]
        P = [sum((q[i - j] * P[j] for j in range(max(0, i - len(q) + 1), min(i, len(P) - 1) + 1)), zero)
             for i in range(k + 2)]
    assert all(len(x) == 0 for x in P[7:])
    m, r, D = var.index("hM"), [], []
    for x in P[:7]:
        d = x.to_dict()
        assert max((e[m] for e in d), default=0) <= 1
        r.append(ctx.from_dict({e: c for e, c in d.items() if e[m] == 0}))
        D.append(ctx.from_dict({tuple(0 if i == m else k for i, k in enumerate(e)): c for e, c in d.items() if e[m]}))
    return r, D


def real_numbers(seconds, seed=1):
    rnd = random.Random(seed)
    num = lambda s: F(max(1, int(2 ** (rnd.gauss(0, s) + 40))), 2 ** 40)
    tried = bad = control = 0
    end = time.time() + seconds
    while time.time() < end:
        s = rnd.choice([.3, 1, 2, 4])
        r1, r2, r3, r4, r6, D1, D2, D3, D4, h = (num(s) for _ in range(10))
        xo = D3 / (2 * D1)
        x = xo * (1 + num(s))
        # choose r5 and D5 so that D(x) < 0 <= A(x)
        r5 = (r3 * x - r1 * x * x) * F(rnd.randrange(1, 1000), 1000)
        if r5 <= 0 or r1 * r2 <= r3 or D3 * r1 <= D1 * r3:
            continue
        Dx = r5 - r3 * x + r1 * x * x
        D5 = rnd.choice([1, F(1001, 1000), 1 + num(2)]) * -Dx / h + D3 * x - D1 * x * x
        A = Dx + h * (D5 - D3 * x + D1 * x * x)
        l1, l0 = D3 * r1 - D1 * r3, D5 * r1 - D1 * r5
        if D5 <= 0 or not (Dx < 0 <= A):
            continue
        if not (D3 * D3 > 4 * D1 * D5 and D3 * (r1 * r2 - r3) > 2 * D1 * (r1 * r4 - r5)):
            continue
        if D5 - D3 * x + D1 * x * x <= 0:
            continue
        Br = r4 - r2 * x + x * x
        S = A * Dx - (Br - h * (D2 * x - D4)) * (r6 - x * Br)
        if D2 * xo * xo + (l1 - D4) * xo - l0 > 0:
            tried += 1
            bad += S <= 0
        else:
            control += S <= 0
    print("  real numbers with (a), (b), (c): %d tried, S <= 0 at %d  %s" % (tried, bad, "ok" if tried and not bad else "FAIL"))
    print("  control, (c) violated: S <= 0 at %d  %s" % (control, "ok" if control else "FAIL"))
    if bad or not tried or not control:
        FAIL.append("real numbers")


def states(r, D, count, seed=2):
    import mpmath as mp
    mp.mp.dps = 60
    rnd = random.Random(seed)
    polys = [[(m, int(c)) for m, c in p.to_dict().items()] for p in r[1:7] + D[1:7]]
    real = lambda q: mp.mpf(q.numerator) / q.denominator

    def roots(c):
        z = mp.polyroots([real(F(x)) for x in c], maxsteps=500, extraprec=500)
        return sorted(mp.re(t) for t in z if abs(mp.im(t)) < mp.mpf(10) ** -40 * (1 + abs(t)))

    seen = inside = bad = 0
    while seen < count:
        s = rnd.choice([.5, 1, 2, 3])
        v = [F(max(1, int(2 ** (rnd.gauss(0, s) + 40))), 2 ** 40) for _ in range(15)]
        pw = [[F(1)] for _ in v]
        for i, x in enumerate(v):
            for _ in range(8):
                pw[i].append(pw[i][-1] * x)
        val = []
        for p in polys:
            t = F(0)
            for m, c in p:
                q = F(c)
                for i, k in enumerate(m):
                    if k:
                        q *= pw[i][k]
                t += q
            val.append(t)
        r1, r2, r3, r4, r5, r6, D1, D2, D3, D4, D5, D6 = val
        dl = roots([r1, -r3, r5])
        ga = roots([1, -r2, r4, -r6]) if r6 > 0 else []
        if not (len(dl) == 2 and len(ga) == 3 and ga[0] < dl[0] < ga[1] < dl[1] < ga[2]):
            continue                                       # r is not Hurwitz with r6 > 0
        seen += 1
        tau = roots([D1, -D3, D5])
        last, ok = dl[1], len(tau) == 2
        up = ok and tau[1] > dl[1]
        for e in range(-12, 13, 3):
            h = F(2) ** e * r1 / D1
            al = roots([r1 + h * D1, -(r3 + h * D3), r5 + h * D5])
            ok = ok and len(al) == 2 and al[0] < al[1] and al[0] < dl[1]
            ok = ok and ((last < al[1] < tau[1]) if up else (last > al[1] > tau[1]))
            if not ok:
                break
            last = al[1]
        if D6 < 0:
            inside += 1
            h = -r6 / D6
            a1, a2, a3, a4, a5 = r1 + h * D1, r2 + h * D2, r3 + h * D3, r4 + h * D4, r5 + h * D5
            mul = lambda p, q: [sum((p[i] * q[k - i] for i in range(len(p)) if 0 <= k - i < len(q)), F(0))
                                for k in range(len(p) + len(q) - 1)]
            AA, BB, CC, DD = [a1, -a3, a5], [1, -a2, a4], [-1, r2, -r4, r6], [r1, -r3, r5]
            S = [y - x for x, y in zip(mul(BB, CC), [F(0)] + mul(AA, DD))]
            ev = lambda p, x: mp.polyval([real(F(c)) for c in p], x)
            ok = ok and all(ev(AA, x) * ev(CC, x) + x * ev(BB, x) * ev(DD, x) < 0 for x in roots(S) if x > 0)
        bad += not ok
    print("  DFC_R states with r Hurwitz: %d, of them in R0: %d, failures: %d  %s" % (seen, inside, bad, "FAIL" if bad or not inside else "ok"))
    if bad or not inside:
        FAIL.append("states")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--package")
    ap.add_argument("--seconds", type=float, default=20)
    ap.add_argument("--states", type=int, default=300)
    a = ap.parse_args()
    for net in ("DFC", "DFC_R"):
        r, D = build(net)
        coefficients(net, r, D, "own")
    states(r, D, a.states)
    if a.package:
        sys.path.insert(0, a.package)
        from lib import builder
        for net in ("DFC", "DFC_R"):
            _, _, r, D = builder.build(net)
            coefficients(net, r, D, "package")
    real_numbers(a.seconds)
    print("FAILED: %s" % FAIL if FAIL else "ALL CHECKS PASS")
    sys.exit(bool(FAIL))
