import os as _os
_HERE = _os.path.dirname(_os.path.abspath(__file__))
import sys; sys.path.insert(0,__file__.rpartition("/")[0] or ".")
import resource; resource.setrlimit(resource.RLIMIT_AS,(3_000_000_000,3_000_000_000))
import json, time, random, sympy as sp, exact_core as E, mymodel as MM
S=json.load(open(_os.path.join(_HERE, '..', '..', 'studies', 'realistic-decoys') + '/saddles.json'))
F=json.load(open(_os.path.join(_HERE, '..', '..', 'studies', 'realistic-decoys') + '/frontier.json'))
design=[(f'{X}:{k}', F[X][k]['free']) for X in F for k in F[X] if isinstance(F[X][k],dict)]
random.seed(7); samp=[(f'saddle{i}', S[i]['free']) for i in random.sample(range(len(S)), 30)]
cells=json.load(open(_os.path.join(_HERE, '..', '..', 'studies', 'realistic-decoys') + '/cell_range.json'))['best']
res={}
for tag, free in design+samp:
    x=E.state(free); nu=E.core_spectrum_count(x); T={k:float(v) for k,v in MM.totals(x).items()}
    row={}
    t0=time.time()
    for X in MM.SPECIES:
        try:
            f,wit=E.firing_decision(x,X); row[X]= (None if f is None else bool(f))
        except Exception as e:
            row[X]='ERR:'+type(e).__name__
    res[tag]=dict(free=free, totals=T, rhp=nu[0], rhp_note=nu[1], fire=row, secs=time.time()-t0)
    print(tag, 'RHP', nu, 'tot', {k:round(v) for k,v in T.items()}, '| fires:', [X for X,v in row.items() if v], '| none:', [X for X,v in row.items() if v is None], '%.1fs'%(time.time()-t0), flush=True)
json.dump(res, open('sel_exact.json','w'), indent=1)
