"""Structured clamped fold lemma (b6 = 0 => b5 > 0), all species where b6 can vanish, NINE and NINE_R; exact (flint).
Certificates (closed form, found by LP then read off):
 X = M: sigma = (hE + hME) * v1, mu = 1 (v1 = flux of M + E -> ME: c1 [+ c3 in NINE_R])
 X = E: sigma = (hM + hME) * v1, mu = 1
 X = ME: sigma = (hM + hE) * L5 * v1 * v5, mu = (hM + hE) * v1 + L5 * v5 (L5 = hMpp + hF + hMppF,
 v5 = flux of Mpp + F -> MppF: c2 [+ c5])
 mirrors (M<->Mpp, E<->F, ME<->MppF, v1<->v5).
Check: P = sigma*b5 - mu*b6 has no negative coefficient and P != 0. On the positive orthant, b6 = 0 gives
sigma*b5 = P > 0, so b5 > 0. (b5 of Mp has only positive coefficients; MpE, MpF have b6 > 0 always.)"""
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import sys, json, plib
ok = True; out = {}
for net in ['NINE', 'NINE_R']:
    S, *_ = plib.bd(net, 'M'); g = dict(zip(S['hn'] + S['cn'], S['ctx'].gens()))
    v1 = g['c1'] + (g['c3'] if net == 'NINE_R' else 0); v5 = g['c2'] + (g['c5'] if net == 'NINE_R' else 0)
    L1 = lambda *s: sum(g['h' + x] for x in s)
    C = {'M': (L1('E', 'ME') * v1, 1), 'E': (L1('M', 'ME') * v1, 1),
         'Mpp': (L1('F', 'MppF') * v5, 1), 'F': (L1('Mpp', 'MppF') * v5, 1),
         'ME': (L1('M', 'E') * L1('Mpp', 'F', 'MppF') * v1 * v5, L1('M', 'E') * v1 + L1('Mpp', 'F', 'MppF') * v5),
         'MppF': (L1('Mpp', 'F') * L1('M', 'E', 'ME') * v5 * v1, L1('Mpp', 'F') * v5 + L1('M', 'E', 'ME') * v1)}
    for X, (sig, mu) in C.items():
        S2, a, b, d, m, i = plib.bd(net, X)
        P = sig * b[m - 1] - mu * b[m]
        neg = sum(1 for c in P.coeffs() if c < 0); good = neg == 0 and P != 0
        ok &= good
        print(net, X, 'P terms', len(P), 'negative', neg, 'OK' if good else 'FAIL')
        out[f'{net}:{X}'] = dict(sigma=str(sig), mu=str(mu), Pterms=len(P))
json.dump(out, open('clamp_certs.json', 'w'), indent=1)
print('CLAMP OK' if ok else 'CLAMP FAIL'); sys.exit(0 if ok else 1)
