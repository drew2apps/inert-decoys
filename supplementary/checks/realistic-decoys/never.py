import os as _os
_HERE = _os.path.dirname(_os.path.abspath(__file__))
import sys; sys.path.insert(0,__file__.rpartition("/")[0] or ".")
import resource; resource.setrlimit(resource.RLIMIT_AS,(3_000_000_000,3_000_000_000))
import json, time, random, exact_core as E
S=json.load(open(_os.path.join(_HERE, '..', '..', 'studies', 'realistic-decoys') + '/saddles.json'))
random.seed(11); idx=random.sample(range(len(S)), 400)
SPX=['M','Mp','M_MAPKK','Mpp_MKP3','Mp_MKP3_dep']
cnt={X:0 for X in SPX}; err={X:0 for X in SPX}; n=0; t0=time.time()
for i in idx:
    x=E.state(S[i]['free']); n+=1
    for X in SPX:
        try:
            f,_=E.firing_decision(x,X)
            if f: cnt[X]+=1; print('FIRES', X, S[i]['free'], flush=True)
        except Exception as ex: err[X]+=1
    if n%50==0: print(n,'states', cnt, err, '%.0fs'%(time.time()-t0), flush=True)
json.dump(dict(n=n,fires=cnt,errors=err), open('never.json','w'), indent=1)
print('FINAL', n, cnt, err)
