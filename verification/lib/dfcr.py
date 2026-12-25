"""Derived DFC_R quantities from builder 1 (variables c0..c5, hMp..hMpF; D_k = b1*Dh_k with b1 = c0 + c2)."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from lib import builder

CN = ['c0', 'c1', 'c2', 'c3', 'c4', 'c5', 'hMp', 'hMpp', 'hE', 'hF', 'hME', 'hMpE', 'hMppF', 'hMpF']


def base(face=False):
    """r, D, Dh (lists indexed 0..6) in c-variables.  face=True: the DFC face c2 = c3 = c4 = c5 = 0 (same ring)."""
    ctx, names, r, D = builder.build('DFC_R')
    assert names == CN
    g = dict(zip(CN, ctx.gens()))
    if face:
        z = {n: 0 for n in ('c2', 'c3', 'c4', 'c5')}
        r = [p.subs(z) for p in r]
        D = [p.subs(z) for p in D]
    b1 = g['c0'] if face else g['c0'] + g['c2']
    Dh = [None]
    for k in range(1, 7):
        q, rem = divmod(D[k], b1)
        assert rem == 0, 'D_k not divisible by b1'
        Dh.append(q)
    return ctx, g, r, D, Dh
