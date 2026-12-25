#Pair-product cost model for the two-level scheme (outer keys over V, inner box over K).
import sys,numpy as np
sys.path.insert(0,'../no-hopf-reversible-certificate')
from nhr_core import build_c
nn,ctx,cs,P5,P6,c,_,_=build_c(verbose=False)
names=list(nn)
def supp(P,vi):
    A=np.array(P.monoms(),dtype=np.int16)[:,vi]; return {tuple(r) for r in np.unique(A,axis=0)}
def ss(A,B): return {tuple(x+y for x,y in zip(a,b)) for a in A for b in B}
for V in (['s','r','R1','R2','R3','R4','y12','x9','v6'],['s','r','R1','R2','R3','R4','y12','x9','v6','u3'],['s','r','R1','R2','R3','R4','b10','y12','x9'],['s','r','R1','R2','R3','R4','y12']):
    vi=[names.index(v) for v in V]; ki=[i for i in range(14) if i not in vi and i!=1]
    S={k:supp(cs[k],vi) for k in range(1,7)}; S['P5']=supp(P5,vi); S['P6']=supp(P6,vi)
    cost=0
    def m(a,b):
        global cost; cost+=len(a)*len(b); return ss(a,b)
    def u(*xs): r=set(); [r.update(x) for x in xs]; return r
    c1,c2,c3,c4,c5,c6=[S[k] for k in range(1,7)]; p5,p6=S['P5'],S['P6']; n5=u(p5,c5)
    d2=u(m(c1,c2),c3); d3=u(m(c3,d2),m(m(c1,c1),c4),m(c1,c5))
    d4=u(m(c4,u(d3,m(c1,c5))),m(c5,u(m(c2,d2),m(c1,c4))),m(c5,c5),m(m(c1,c6),d2))
    cD4=cost
    b1=u(m(c3,d3),m(m(c1,c5),d2),m(m(m(c1,c1),c1),c6))
    b2=u(m(p5,u(m(c2,d2),m(c1,c4),p5,c5)),m(m(c1,p6),u(m(c1,c2),c3)))
    cB=cost
    T=u(m(p5,d4),m(p6,b1),m(n5,b2))
    print(V,'| inputs keys',[len(S[k]) for k in range(1,7)],'d3',len(d3),'d4',len(d4),'b2',len(b2),'T',len(T),'| pairs to D4',cD4,'to B2',cB,'to T',cost,flush=True)
