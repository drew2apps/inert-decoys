import json,sys,numpy as np; from mklib import *; from scan import scan; from near import kpoint
res={}
for f in ['cert_pubtotals_026.json','cert_near_026.json']:
    x,k=kpoint(f); c=np.log10(x[[0,3,4]]); lo,hi=c.min()-3,c.max()+3
    runs=[('base',None,1),('k15=0',15,0)]+[(f'k{j}=0',j,0) for j in (1,4,7,10,12)]+[(f'k15x{w:g}',15,w) for w in (1e-3,1e-2,0.1,0.3,3,10)]
    for name,j,fac in runs:
        kk=k.copy()
        if j is not None: kk[j]*=fac
        o,p=scan(kk,n=56,lo=lo,hi=hi); res[f+':'+name]=dict(counts=o,ex=p[:2]); print(f[:-5],name,o,flush=True)
json.dump(res,open('knock.json','w'),indent=1)
