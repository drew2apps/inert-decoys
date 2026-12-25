import json,numpy as np; from mklib import *; from scan import scan
ws=np.logspace(-2,5,15); res=[]
for w in ws:
    k=KPUB.copy(); k[15]*=w; o,_=scan(k,n=40,lo=-3,hi=6); res.append(o['focus2'])
print('published constants, k15 x w, Kd(nM):',np.round(KPUB[14]/(ws*KPUB[15]),4).tolist()); print('focus2',res)
json.dump(dict(w=ws.tolist(),Kd=(KPUB[14]/(ws*KPUB[15])).tolist(),focus2=res),open('pubkd.json','w'))
