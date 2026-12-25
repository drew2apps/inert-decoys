"""Kinase/phosphatase mirror (exact, independently checked: exact polynomial identity, flint). The relabelling
 M<->Mpp, E<->F, ME<->MppF, MpE<->MpF, Mp fixed; NINE: c1<->c2; NINE_R also c3<->c5, c4<->c6
maps each network's reaction set onto itself (checked) and the reduced coefficients a_k onto themselves (checked);
hence b_k, d_k for X are those of mirror(X) after relabelling, and every statement proved for M (ME) holds for
Mpp (MppF)."""
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import sys, plib, clib
SW = {'M': 'Mpp', 'Mpp': 'M', 'E': 'F', 'F': 'E', 'ME': 'MppF', 'MppF': 'ME', 'MpE': 'MpF', 'MpF': 'MpE', 'Mp': 'Mp'}
CSW = {'NINE': {'c1': 'c2', 'c2': 'c1'},
       'NINE_R': {'c1': 'c2', 'c2': 'c1', 'c3': 'c5', 'c5': 'c3', 'c4': 'c6', 'c6': 'c4'}}
ok = True
for net in ['NINE', 'NINE_R']:
    sp_, rx, cyc = clib.qlib.NETS[net]
    canon = lambda side: tuple(sorted(side.split('+')))
    R1 = sorted((canon(a), canon(b)) for a, b in rx)
    R2 = sorted((tuple(sorted(SW[s] for s in canon(a))), tuple(sorted(SW[s] for s in canon(b)))) for a, b in rx)
    ok &= (R1 == R2)
    S = clib.setup(net); a = clib.reduce(clib.coeffs(S)); ctx = S['ctx']; names = S['hn'] + S['cn'] + ['u']
    g = dict(zip(names, ctx.gens()))
    perm = {('h' + k): ('h' + v) for k, v in SW.items()}; perm.update(CSW[net]); perm['u'] = 'u'
    sub = [g[perm.get(nm, nm)] for nm in names]
    same = all(x.compose(*sub) == x for x in a)
    ok &= same
    for X in ['M', 'ME']:
        _, _, b, d, m, i = plib.bd(net, X); _, _, b2, d2, _, _ = plib.bd(net, SW[X])
        e = all(x.compose(*sub) == y for x, y in zip(b + d, b2 + d2)); ok &= e
        print(net, X, '->', SW[X], 'b,d mapped exactly:', e)
    print(net, 'reaction set invariant:', R1 == R2, ' a_k invariant:', same)
print('MIRROR OK' if ok else 'MIRROR FAIL'); sys.exit(0 if ok else 1)
