import os as _os
_HERE = _os.path.dirname(_os.path.abspath(__file__))
import sys; sys.path.insert(0,__file__.rpartition("/")[0] or ".")
import resource; resource.setrlimit(resource.RLIMIT_AS,(3_000_000_000,3_000_000_000))
import json, time, numpy as np, exact_core as E, fast as Fm
S=json.load(open(_os.path.join(_HERE, '..', '..', 'studies', 'realistic-decoys') + '/saddles.json'))
SPX=['M','Mp','M_MAPKK','Mpp_MKP3','Mp_MKP3_dep']
cnt={X:0 for X in SPX}; err={X:0 for X in SPX}; hits=[]
t0=time.time()
for i,s in enumerate(S):
    x=E.state(s['free'])
    for X in SPX:
        try:
            f,wit=E.firing_decision(x,X)
            if f:
                cnt[X]+=1
                xf=Fm.ss(*s['free']); J=Fm.jac(xf); w=float(wit); ph=Fm.phi(J,X,w); ab=Fm.binder(ph,w)
                a,b=ab if ab else (float('nan'),float('nan')); xX=xf[Fm.IX[X]]
                hits.append(dict(X=X,free=s['free'],w=w,period_min=2*np.pi/w/60,kon_max_per_M_s=b/xX*1e9,alpha=a,beta=b,x_X=xX))
        except Exception as ex: err[X]+=1
    if i%200==0: print(i,cnt,err,'%.0fs'%(time.time()-t0),flush=True)
json.dump(dict(n=len(S),fires=cnt,errors=err,hits=hits), open('never_all.json','w'), indent=1, default=float)
print('FINAL over',len(S),'saddles:',cnt,'errors',err)
for h in hits: print(f"  {h['X']:12s} w={h['w']:.3g} period={h['period_min']:.0f} min kon_max={h['kon_max_per_M_s']:.3g}/M/s x_X={h['x_X']:.3g} nM")
