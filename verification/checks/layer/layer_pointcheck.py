"""Library-independent cross-check (pure Python Fractions, no flint, no sympy): evaluate both sides of the segment/class
identity at random rational points (x, tau) and compare exactly. A nonzero residual polynomial would be detected with
probability ~1 (Schwartz-Zippel). The field is computed directly from species concentrations at the point.
usage: python3 -I rv_pointcheck.py <cert.json> <npoints> <seed>"""
import sys, json, random
from fractions import Fraction as Fr
R = [({'M': 1, 'E': 1}, {'ME': 1}, 'a1'), ({'ME': 1}, {'M': 1, 'E': 1}, 'b1'), ({'ME': 1}, {'Mp': 1, 'E': 1}, 'k1'),
     ({'Mp': 1, 'E': 1}, {'MpE': 1}, 'a2'), ({'MpE': 1}, {'Mp': 1, 'E': 1}, 'b2'), ({'MpE': 1}, {'Mpp': 1, 'E': 1}, 'k2'),
     ({'Mpp': 1, 'F': 1}, {'MppF': 1}, 'a3'), ({'MppF': 1}, {'Mpp': 1, 'F': 1}, 'b3'), ({'MppF': 1}, {'Mp': 1, 'F': 1}, 'l2'),
     ({'Mp': 1, 'F': 1}, {'MpF': 1}, 'a4'), ({'MpF': 1}, {'Mp': 1, 'F': 1}, 'b4'), ({'MpF': 1}, {'M': 1, 'F': 1}, 'l1')]
SP = ['M', 'Mp', 'Mpp', 'E', 'F', 'ME', 'MpE', 'MppF', 'MpF']
def main(path, npts, seed):
    C = json.load(open(path)); rng = random.Random(seed); k = {a: Fr(b) for a, b in C['params'].items()}
    seg = C['kind'] == 'segment'; ta = [Fr(v) for v in C['theta_a']]; tb = [Fr(v) for v in C['theta_b']]
    sS, sE, sF = [Fr(v) for v in C['scales']]; ctr = Fr(C['centre']); gs = Fr(C['gscale']); cs = [Fr(v) for v in C['cscale']]; eta = Fr(C['eta'])
    V = [(tuple(m), Fr(c)) for m, c in C['V']]; Gs = [[[Fr(v) for v in row] for row in G] for G in C['G']]
    scal = {'M': sS, 'Mp': sS, 'Mpp': sS, 'ME': sE, 'MpE': sE, 'E': sE, 'F': sF, 'MppF': sF, 'MpF': sF}; free = ['M', 'Mp', 'E', 'F', 'ME', 'MppF']
    out = []
    for _ in range(npts):
        x = [Fr(rng.randint(-999, 999), rng.randint(1, 997)) for _ in range(6)]; t = Fr(rng.randint(-999, 999), rng.randint(1, 997)) if seg else Fr(0)
        ST, ET, FT = [(1 - t) * ta[i] + t * tb[i] for i in range(3)]
        c = {s: (x[i] + ctr) * scal[s] for i, s in enumerate(free)}
        c['MpE'] = ET - c['E'] - c['ME']; c['MpF'] = FT - c['F'] - c['MppF']; c['Mpp'] = ST - c['M'] - c['Mp'] - c['ME'] - c['MpE'] - c['MppF'] - c['MpF']
        dot = {s: Fr(0) for s in SP}
        for rea, pro, nm in R:
            r = k[nm]
            for s in rea: r *= c[s]
            for s in SP: dot[s] += r * (pro.get(s, 0) - rea.get(s, 0))
        f = [dot[s] / scal[s] / gs for s in free]; fb = [f[i] / cs[i] for i in range(6)]
        g = [c[s] / scal[s] for s in ['M', 'Mp', 'E', 'F', 'ME', 'MppF', 'MpE', 'MpF', 'Mpp']]
        w = fb + [x[j] * fb[i] for i in range(6) for j in range(6)]
        pts = x + ([t] if seg else [])
        grad = [Fr(0)] * 6
        for m, cf in V:
            for i in range(6):
                if m[i]:
                    term = cf * m[i]
                    for v in range(len(m)):
                        e = m[v] - (1 if v == i else 0)
                        if e: term *= pts[v] ** e
                    grad[i] += term
        lhs = -sum(grad[i] * f[i] for i in range(6)) - eta * sum(v * v for v in fb)
        mults = []
        if seg:
            mults += [((1 - t) ** 2, w), (2 * t * (1 - t), w), (t * t, w)]
            for gi in g: mults += [((1 - t) * gi, fb), (t * gi, fb)]
        else:
            mults += [(Fr(1), w)] + [(gi, fb) for gi in g]
        mults += [(g[i] * g[j], fb) for i in range(9) for j in range(i, 9)]
        rhs = Fr(0)
        for (mu, b), G in zip(mults, Gs):
            n = len(b); rhs += mu * sum(b[a] * sum(G[a][bb] * b[bb] for bb in range(n)) for a in range(n))
        out.append(lhs == rhs)
    return out
if __name__ == '__main__':
    r = main(sys.argv[1], int(sys.argv[2]), int(sys.argv[3])); print(json.dumps(dict(file=sys.argv[1].split('/')[-1], points=len(r), all_equal=all(r))))
