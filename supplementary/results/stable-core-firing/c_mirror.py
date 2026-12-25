"""Kinase/phosphatase mirror of NINE / NINE_R: M<->Mpp, E<->F, ME<->MppF, MpE<->MpF, Mp fixed; reactions mapped
accordingly. Maps a verified witness for X to one for mirror(X), then the mirrored witness is re-verified from scratch."""
import json, sys
from fractions import Fraction as Fr
sys.path.insert(0, '../decoy-criterion'); import qlib
SIG = dict(M='Mpp', Mpp='M', E='F', F='E', ME='MppF', MppF='ME', MpE='MpF', MpF='MpE', Mp='Mp', Z='Z')
def mir_species(s):
    if s.endswith('Z') and s != 'Z': return SIG[s[:-1]] + 'Z'
    return SIG[s]
def mir_complex(c): return '+'.join(sorted((mir_species(s) for s in c.split('+')), key=lambda t: t))
fn, idx = sys.argv[1], int(sys.argv[2])
d = json.load(open(fn)); it = d[idx] if isinstance(d, list) else d; w = it['witness']
sp_, rx = w['species'], [tuple(r) for r in w['reactions']]
net = w['net']; X2 = SIG[w['X']]
sp2, rx2 = qlib.extend(*qlib.NETS[net][:2], X2)
xmap = {mir_species(s): Fr(v) for s, v in zip(sp_, w['x'])}
canon = lambda r: (frozenset(r[0].split('+')), frozenset(r[1].split('+')))
kmap = {canon((mir_complex(a), mir_complex(b))): Fr(k) for (a, b), k in zip(rx, w['k'])}
x2 = [xmap[s] for s in sp2]; k2 = [kmap[canon(r)] for r in rx2]
# re-verify: steady state, core Hurwitz, extended (l^2+w^2) | chi, others Hurwitz
N, Y = qlib.matrices(sp2, rx2)
v = []
for r in range(len(rx2)):
    f = k2[r]
    for s in range(len(sp2)): f *= x2[s] ** Y[s][r]
    v.append(f)
J = qlib.jac(N, Y, v, x2); om = Fr(w['omega'])
u, vv = qlib.kernel_vector(J, om)
out = dict(witness=dict(net=net, X=X2, species=sp2, reactions=rx2, k=[str(e) for e in k2], x=[str(e) for e in x2], omega=w['omega'],
                        u=[str(e) for e in u], v=[str(e) for e in vv], mirrored_from=fn + ':%d' % idx))
json.dump([out], open('cex_mirror_%s_%s.json' % (net, X2), 'w'), indent=1)
print('mirrored', w['X'], '->', X2, net)
