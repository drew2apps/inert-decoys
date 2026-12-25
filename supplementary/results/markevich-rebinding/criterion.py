"""Study-D-style root locus in w = k15 scale at FIXED free (M,E,F): the steady state persists for all w
(M_F absorbs it), and the class char. polynomial is affine in w (rank-one change). Count RHP roots at w=0, w->inf."""
import json,numpy as np; from mklib import *; from scan import scan; from near import kpoint
def nrhp(k,M,E,F):
    x=steady(M,E,F,k); ev=np.linalg.eigvals(classA(x,k)); s=np.abs(ev).max()
    return int((ev.real>1e-10*s).sum()), float(np.linalg.det(-classA(x,k)))
out={}
for f in ['cert_pubtotals_026.json','cert_near_026.json']:
    x,k=kpoint(f); c=np.log10(x[[0,3,4]]); _,pts=scan(k,n=56,lo=c.min()-3,hi=c.max()+3)
    rows=[]
    for p in pts[:50]:
        M,E,F=p[:3]; r=[]
        for w in (0,1,1e8):
            kk=k.copy(); kk[15]*=w; r.append(nrhp(kk,M,E,F))
        # affine check of det in w
        kk=k.copy(); kk[15]*=2; d2=nrhp(kk,M,E,F)[1]
        rows.append(dict(MEF=p[:3],n0=r[0][0],n1=r[1][0],ninf=r[2][0],det0=r[0][1],det1=r[1][1],det2=d2,
                         affine_err=abs(d2-2*r[1][1]+r[0][1])/abs(r[1][1])))
    out[f]=rows
    print(f,'points',len(rows),'(n0,n1,ninf) set',sorted({(r['n0'],r['n1'],r['ninf']) for r in rows}),
          'det signs const',all(np.sign(r['det0'])==np.sign(r['det1'])==np.sign(r['det2']) for r in rows),
          'max affine err',max(r['affine_err'] for r in rows))
json.dump(out,open('criterion.json','w'),indent=1)
