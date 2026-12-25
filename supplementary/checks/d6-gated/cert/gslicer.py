# Stream the G-graded slices of Delta5(Q_t) in a shift chart (T: hMpp = hE + tau; S: hE = hMpp + sig).
# G = (t, a, b, u...) do not occur in D6s, so each slice is a polynomial in the 8 H variables only.
import sys, os, time, itertools, functools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from d5slices import setup, hurwitz_expansion, to_flint, mem
import flint, sympy as sp
class Slicer:
    def __init__(self, NET, CH):
        s = setup(NET, CH); self.s = s; self.H, self.G = s['H'], s['G']; W = s['W']
        nH = len(self.H)
        self.cW = flint.fmpz_mpoly_ctx.get(W, 'lex'); self.cH = flint.fmpz_mpoly_ctx.get(self.H, 'lex')
        self.qs = []
        for e in s['q']:
            P = to_flint(e, self.cW, W); parts = {}
            for m, c in zip(P.monoms(), P.coeffs()):
                parts.setdefault(tuple(int(x) for x in m[nH:]), {})[tuple(int(x) for x in m[:nH])] = int(c)
            self.qs.append({k: self.cH.from_dict(v) for k, v in parts.items()})
        self.EXP = hurwitz_expansion()
        self.one = self.cH.from_dict({tuple([0]*nH): 1})
        self.nG = len(self.G)
        self.memo = {}
    def targets(self):
        T = set()
        for m in self.EXP:
            combos = {tuple([0]*self.nG)}
            for i, e in enumerate(m):
                for _ in range(e): combos = {tuple(a+b for a, b in zip(c, k)) for c in combos for k in self.qs[i]}
            T |= combos
        return sorted(T)
    def pprod(self, idx, key):
        if len(idx) == 0: return self.one if not any(key) else None
        if len(idx) == 1: return self.qs[idx[0]].get(key)
        ck = (idx, key)
        if len(idx) <= 3 and ck in self.memo: return self.memo[ck]
        acc = None
        for k2, P2 in self.qs[idx[-1]].items():
            k1 = tuple(a - b for a, b in zip(key, k2))
            if min(k1) < 0: continue
            P1 = self.pprod(idx[:-1], k1)
            if P1 is None: continue
            pr = P1 * P2; acc = pr if acc is None else acc + pr
        if acc is not None and acc.is_zero(): acc = None
        if len(idx) <= 3:
            self.memo[ck] = acc
            if len(self.memo) > 200000: self.memo.clear()
        return acc
    def slice(self, key):
        S = None
        for m, c in self.EXP.items():
            facs = sorted([i for i, e in enumerate(m) for _ in range(e)])
            P = self.pprod(tuple(facs), key)
            if P is None: continue
            P = P * int(c); S = P if S is None else S + P
        return None if S is None or S.is_zero() else S
if __name__ == '__main__':
    NET, CH = sys.argv[1], sys.argv[2]
    sl = Slicer(NET, CH); T = sl.targets()
    print(NET, CH, 'H', sl.H, 'G', sl.G, 'q slices', [len(q) for q in sl.qs], 'targets', len(T), flush=True)
    import random; random.seed(5); samp = random.sample(T, min(int(sys.argv[3]), len(T)))
    tot = 0; tt = 0
    for k in samp:
        t0 = time.time(); S = sl.slice(k); dt = time.time() - t0
        n = 0 if S is None else len(S); ng = 0 if S is None else sum(1 for c in S.coeffs() if c < 0)
        tot += n; tt += dt
        print(k, n, ng, round(dt, 2), round(mem(), 2), flush=True)
    print('mean terms', tot / len(samp), 'est total', tot / len(samp) * len(T), 'mean s', tt / len(samp))
