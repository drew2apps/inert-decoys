"""check `sign-lemmas-and-witnesses` (independent check of earlier study `sign-lemmas-and-witnesses`). Independent exact symbolic coefficients of det(lam I - J) for NINE / NINE_R
by the principal-minor expansion E_k = sum_{|S|=k} det J[S,S] (no Cauchy-Binet), J typed from the chemistry here.
Polynomials: dict exponent-tuple -> int. Does not import any study code."""
import itertools, re, sys
SP = ['M', 'Mp', 'Mpp', 'E', 'F', 'ME', 'MpE', 'MppF', 'MpF']
def P_add(p, q, s=1):
    o = dict(p)
    for m, c in q.items():
        o[m] = o.get(m, 0) + s * c
        if o[m] == 0: del o[m]
    return o
def P_mul(p, q):
    o = {}
    for a, x in p.items():
        for b, y in q.items():
            m = tuple(i + j for i, j in zip(a, b)); o[m] = o.get(m, 0) + x * y
    return {m: c for m, c in o.items() if c}
def network(name):
    # reactions typed from the chemistry: (reactants, products, flux as {var: coeff} with '1' constant)
    core = [('M E', 'ME', {'1': 1}), ('ME', 'Mp E', {'1': 1}),
            ('Mp E', 'MpE', {'f': 1}), ('MpE', 'Mpp E', {'f': 1}),
            ('Mpp F', 'MppF', {'f': 1}), ('MppF', 'Mp F', {'f': 1}),
            ('Mp F', 'MpF', {'1': 1}), ('MpF', 'M F', {'1': 1})]
    if name == 'NINE':
        fv = ['f']; rx = core
    else:
        fv = ['f', 'r1', 'r2', 'r3', 'r4']
        rx = [('M E', 'ME', {'1': 1, 'r1': 1}), ('ME', 'M E', {'r1': 1}), ('ME', 'Mp E', {'1': 1}),
              ('Mp E', 'MpE', {'f': 1, 'r2': 1}), ('MpE', 'Mp E', {'r2': 1}), ('MpE', 'Mpp E', {'f': 1}),
              ('Mpp F', 'MppF', {'f': 1, 'r3': 1}), ('MppF', 'Mpp F', {'r3': 1}), ('MppF', 'Mp F', {'f': 1}),
              ('Mp F', 'MpF', {'1': 1, 'r4': 1}), ('MpF', 'Mp F', {'r4': 1}), ('MpF', 'M F', {'1': 1})]
    V = fv + ['h' + s for s in SP]; nv = len(V)
    def mono(var):
        m = [0] * nv
        if var != '1': m[V.index(var)] = 1
        return tuple(m)
    flux = [{mono(k): c for k, c in fl.items()} for _, _, fl in rx]
    # steady-state check: sum_r N[s,r] v_r == 0 as polynomials
    for s in SP:
        tot = {}
        for (a, b, _), fl in zip(rx, flux):
            n = b.split().count(s) - a.split().count(s)
            if n: tot = P_add(tot, fl, n)
        assert tot == {}, (name, s, tot)
    n = len(SP); J = [[{} for _ in SP] for _ in SP]
    for (a, b, _), fl in zip(rx, flux):
        for j, sj in enumerate(SP):
            y = a.split().count(sj)
            if not y: continue
            hj = mono('h' + sj)
            for i, si in enumerate(SP):
                nn = b.split().count(si) - a.split().count(si)
                if nn: J[i][j] = P_add(J[i][j], P_mul(fl, {hj: nn * y}))
    return V, rx, J
def det_poly(M):
    k = len(M); memo = {}
    def d(r, cols):  # det of rows r.. with column set cols (sorted tuple)
        if r == k: return {(): 1} if False else None
        key = (r, cols)
        if key in memo: return memo[key]
        out = {}
        for idx, c in enumerate(cols):
            e = M[r][c]
            if not e: continue
            rest = cols[:idx] + cols[idx + 1:]
            sub = d(r + 1, rest) if r + 1 < k else ONE
            if sub is None or not sub: continue
            out = P_add(out, P_mul(e, sub), -1 if idx % 2 else 1)
        memo[key] = out; return out
    return d(0, tuple(range(k)))
def charcoeffs(name, ks=range(1, 10)):
    global ONE
    V, rx, J = network(name); ONE = {tuple([0] * len(V)): 1}
    out = {}
    for k in ks:
        Ek = {}
        for S in itertools.combinations(range(9), k):
            Ek = P_add(Ek, det_poly([[J[i][j] for j in S] for i in S]))
        out[k] = {m: (-1) ** k * c for m, c in Ek.items() if c}   # a_k = (-1)^k E_k
    return V, out
def lean_literal(path, name):
    txt = open(path).read()
    i = txt.index('def %s : Poly := [' % name); j = txt.index(']\n', txt.index('def', i + 4) - 3 if False else i)
    body = txt[i:txt.index(')]', i) + 2]
    return {tuple(int(x) for x in m.split(',')): int(c) for m, c in re.findall(r'\(\[([0-9, ]+)\],\s*(-?\d+)\)', body)}
