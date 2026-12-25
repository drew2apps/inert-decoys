"""Reaction-network structure theory in exact arithmetic (python-flint for linear algebra)."""
import json, itertools
from fractions import Fraction as Fr
from functools import reduce
import operator
import flint
import numpy as np


def load(path):
    return json.load(open(path))


class Net:
    """n species, r reactions. Y[i][j] reactant exponent, Nm[i][j] net change (Fractions), k[j] published rate
    constant, x0 published initial amounts (or None)."""

    def __init__(self, rec, mid='', variant='published'):
        """variant 'structural': reactions whose published rate constant is zero are kept (k = 0 recorded)."""
        self.mid, self.name, self.variant = mid, rec.get('name', ''), variant
        self.species = rec['species']; n = self.n = len(self.species)
        R = rec['structural']['reactions'] if (variant == 'structural' and 'structural' in rec) else rec['reactions']
        r = self.r = len(R)
        self.Y = [[0] * r for _ in range(n)]; self.Nm = [[Fr(0)] * r for _ in range(n)]
        self.k = [Fr(x['k']) for x in R]
        for j, x in enumerate(R):
            for v, e in x['alpha'].items():
                self.Y[int(v)][j] = int(e)
            for v, c in x['nu'].items():
                self.Nm[int(v)][j] = Fr(c)
        self.integer = all(c.denominator == 1 for row in self.Nm for c in row)
        self.x0 = [Fr(v) if v is not None else None for v in rec.get('init', [None] * n)]
        self.flags = rec.get('flags', []); self.category = rec.get('category')
        self._cache = {}

    # ----- numerics -----
    def arrays(self):
        if 'arr' not in self._cache:
            self._cache['arr'] = (np.array(self.Y, float), np.array([[float(c) for c in row] for row in self.Nm]),
                                  np.array([float(c) for c in self.k]))
        return self._cache['arr']

    def rhs_exact(self, x, k=None):
        k = self.k if k is None else k
        mon = [k[j] * reduce(operator.mul, (x[i] ** self.Y[i][j] for i in range(self.n) if self.Y[i][j]), Fr(1))
               for j in range(self.r)]
        return [sum((self.Nm[i][j] * mon[j] for j in range(self.r) if self.Nm[i][j] != 0), Fr(0)) for i in range(self.n)]

    # ----- exact linear algebra -----
    def Nq(self):
        return flint.fmpq_mat(self.n, self.r, [flint.fmpq(c.numerator, c.denominator) for row in self.Nm for c in row])

    def rank(self):
        if 's' not in self._cache:
            self._cache['s'] = self.Nq().rank() if self.r else 0
        return self._cache['s']

    def conservation(self):
        """(W, piv): W = reduced row echelon basis of the left kernel of N (list of rows of Fractions), piv = pivot
        column of each row."""
        if 'W' not in self._cache:
            n, r = self.n, self.r
            # left kernel of N = kernel of N^T
            A = flint.fmpq_mat(r, n, [flint.fmpq(self.Nm[i][j].numerator, self.Nm[i][j].denominator)
                                      for j in range(r) for i in range(n)])
            R, rk = A.rref()
            pivs = []
            row = 0
            for c in range(n):
                if row < rk and R[row, c] != 0:
                    pivs.append(c); row += 1
            free = [c for c in range(n) if c not in pivs]
            basis = []
            for f in free:
                v = [Fr(0)] * n; v[f] = Fr(1)
                for i, p in enumerate(pivs):
                    q = R[i, f]; v[p] = -Fr(int(q.p), int(q.q))
                basis.append(v)
            if basis:
                Bm = flint.fmpq_mat(len(basis), n, [flint.fmpq(c.numerator, c.denominator) for v in basis for c in v])
                Rr, rk2 = Bm.rref()
                W = [[Fr(int(Rr[i, j].p), int(Rr[i, j].q)) for j in range(n)] for i in range(rk2)]
                piv = [next(j for j in range(n) if W[i][j] != 0) for i in range(rk2)]
            else:
                W, piv = [], []
            self._cache['W'] = (W, piv)
        return self._cache['W']

    # ----- complexes, linkage classes, deficiency -----
    def complex_graph(self):
        if 'cg' in self._cache:
            return self._cache['cg']
        cid = {}; edges = set()
        for j in range(self.r):
            a = tuple(Fr(self.Y[i][j]) for i in range(self.n))
            b = tuple(Fr(self.Y[i][j]) + self.Nm[i][j] for i in range(self.n))
            for c in (a, b):
                cid.setdefault(c, len(cid))
            edges.add((cid[a], cid[b]))
        m = len(cid)
        # union-find for linkage classes
        par = list(range(m))
        def find(u):
            while par[u] != u:
                par[u] = par[par[u]]; u = par[u]
            return u
        for a, b in edges:
            par[find(a)] = find(b)
        link = {}
        for u in range(m):
            link.setdefault(find(u), []).append(u)
        # strongly connected components (Tarjan, iterative)
        adj = [[] for _ in range(m)]
        for a, b in edges:
            adj[a].append(b)
        index = [None] * m; low = [0] * m; on = [False] * m; st = []; comp = [None] * m; cnt = [0]; nc = [0]
        for root in range(m):
            if index[root] is not None:
                continue
            work = [(root, 0)]
            while work:
                v, pi = work.pop()
                if pi == 0:
                    index[v] = low[v] = cnt[0]; cnt[0] += 1; st.append(v); on[v] = True
                rec = False
                for i in range(pi, len(adj[v])):
                    w = adj[v][i]
                    if index[w] is None:
                        work.append((v, i + 1)); work.append((w, 0)); rec = True; break
                    elif on[w]:
                        low[v] = min(low[v], index[w])
                if rec:
                    continue
                if low[v] == index[v]:
                    while True:
                        w = st.pop(); on[w] = False; comp[w] = nc[0]
                        if w == v:
                            break
                    nc[0] += 1
                if work:
                    u = work[-1][0]; low[u] = min(low[u], low[v])
        terminal = set(range(nc[0]))
        for a, b in edges:
            if comp[a] != comp[b]:
                terminal.discard(comp[a])
        self._cache['cg'] = dict(m=m, edges=edges, link=list(link.values()), comp=comp, n_scc=nc[0], terminal=terminal,
                                 cid=cid)
        return self._cache['cg']

    def deficiency(self):
        g = self.complex_graph()
        return g['m'] - len(g['link']) - self.rank()

    def weakly_reversible(self):
        g = self.complex_graph()
        return all(len({g['comp'][u] for u in lc}) == 1 for lc in g['link'])

    def deficiency_one_conditions(self):
        """Feinberg's deficiency one theorem hypotheses: each linkage class has deficiency <= 1, they sum to the
        deficiency, and each linkage class has exactly one terminal strong linkage class."""
        g = self.complex_graph(); inv = {v: c for c, v in g['cid'].items()}
        tot = 0
        for lc in g['link']:
            if len({g['comp'][u] for u in lc} & g['terminal']) != 1:
                return False
            vecs = [[inv[u][i] - inv[lc[0]][i] for i in range(self.n)] for u in lc[1:]]
            sl = flint.fmpq_mat(len(vecs), self.n, [flint.fmpq(c.numerator, c.denominator) for v in vecs for c in v]).rank() if vecs else 0
            dl = len(lc) - 1 - sl
            if dl > 1:
                return False
            tot += dl
        return tot == self.deficiency()

    def structural_verdict(self):
        """Verdicts that hold for ALL positive rate constants (quoted theorems)."""
        d = self.deficiency(); wr = self.weakly_reversible()
        if d == 0:
            return ('MONO_EXACTLY_ONE', 'deficiency zero, weakly reversible') if wr else \
                   ('NO_POSITIVE_STEADY_STATE', 'deficiency zero, not weakly reversible')
        if self.deficiency_one_conditions():
            return ('MONO_EXACTLY_ONE', 'deficiency one theorem, weakly reversible') if wr else \
                   ('MONO_AT_MOST_ONE', 'deficiency one theorem')
        return (None, '')
