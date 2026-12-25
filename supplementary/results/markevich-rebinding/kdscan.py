import json,numpy as np; from mklib import *; from scan import scan; from near import kpoint
out={}
for f in ['cert_pubtotals_026.json','cert_near_026.json']:
    x,k=kpoint(f); c=np.log10(x[[0,3,4]]); lo,hi=c.min()-3,c.max()+3; tag=f[5:-9]
    ws=np.logspace(-1.5,1.5,19); cnt=[]
    for w in ws:
        kk=k.copy(); kk[15]*=w; o,_=scan(kk,n=40,lo=lo,hi=hi); cnt.append(o['focus2'])
    rev=[]
    for j in range(16):
        kk=k.copy(); kk[j]=KPUB[j]; o,_=scan(kk,n=40,lo=lo,hi=hi); rev.append(o['focus2'])
    kk=k.copy(); kk[[14,15]]=KPUB[[14,15]]; o,_=scan(kk,n=40,lo=lo,hi=hi); rev.append(o['focus2'])
    out[tag]=dict(w=ws.tolist(),Kd_nM=(k[14]/(ws*k[15])).tolist(),focus2=cnt,revert_one=rev,k=k.tolist(),
                  Kd_star=float(k[14]/k[15]),Kd_pub=float(KPUB[14]/KPUB[15]))
    print(tag,'Kd*',k[14]/k[15],'counts',cnt,'\n revert',rev,flush=True)
json.dump(out,open('kdscan.json','w'),indent=1)
