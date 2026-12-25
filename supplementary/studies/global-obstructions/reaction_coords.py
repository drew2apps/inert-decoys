"""Monotonicity in reaction coordinates (Angeli-De Leenheer-Sontag 2010): the extent dynamics
xi' = R(x0 + N xi) has Jacobian Jr = DR(x) N (NR x NR).  Orthant-monotone (some signature) for all states requires each
off-diagonal entry of Jr to keep one sign over all states and the sign graph to be balanced (no negative cycle).
We test mass-action DFC (reversible and irreversible binding) by sampling states and rates."""
import sys; sys.path.insert(0, __file__.rsplit("/",1)[0])
import numpy as np, itertools
from dfcmodel import *
def DR(x,p):
    D=np.zeros((NR,NS))
    for j,(a,_) in enumerate(R):
        for s in a: D[j,s]=p[j]*np.prod([x[t] for t in a if t!=s])
    return D
rng=np.random.default_rng(3)
for irr in (0,1):
    keep=[j for j in range(NR) if not (irr and j in (1,4,7,10))]
    sgn=np.zeros((len(keep),len(keep)),int); mixed=np.zeros_like(sgn,dtype=bool)
    for _ in range(3000):
        p=10**rng.uniform(-2,2,12); x=10**rng.uniform(-2,2,9)
        Jr=(DR(x,p)@N)[np.ix_(keep,keep)]
        s=np.sign(np.where(np.abs(Jr)>1e-12*np.abs(Jr).max(),Jr,0)).astype(int)
        for a in range(len(keep)):
            for b in range(len(keep)):
                if a==b or s[a,b]==0: continue
                if sgn[a,b]==0: sgn[a,b]=s[a,b]
                elif sgn[a,b]!=s[a,b]: mixed[a,b]=True
    nm=mixed.sum()
    # balance test on the constant-sign part (undirected signed graph, entries a<-b and b<-a must agree)
    G={}
    ok=True
    for a in range(len(keep)):
        for b in range(len(keep)):
            if a!=b and sgn[a,b]!=0 and not mixed[a,b]:
                G.setdefault(a,[]).append((b,sgn[a,b])); G.setdefault(b,[]).append((a,sgn[a,b]))
    col={}
    for s0 in range(len(keep)):
        if s0 in col: continue
        col[s0]=1; st=[s0]
        while st:
            u=st.pop()
            for v,sg in G.get(u,[]):
                c=col[u]*sg
                if v not in col: col[v]=c; st.append(v)
                elif col[v]!=c: ok=False
    print(f"irr={irr}: reactions={len(keep)} off-diagonal entries with MIXED sign over states/rates: {nm}; constant-sign part balanced: {ok}")
# witness: shortest negative cycle at one generic state (irreversible binding, 8 reactions)
names=['bind1','unb1','cat1','bind2','unb2','cat2','bind3','unb3','cat3','bind4','unb4','cat4']
keep=[0,2,3,5,6,8,9,11]; p=np.ones(12); x=np.ones(9)
Jr=(DR(x,p)@N)[np.ix_(keep,keep)]
n=len(keep)
for a in range(n):
    for b in range(n):
        if a<b and Jr[a,b]!=0 and Jr[b,a]!=0 and np.sign(Jr[a,b])!=np.sign(Jr[b,a]):
            print('sign-asymmetric pair:',names[keep[a]],names[keep[b]],Jr[a,b],Jr[b,a])
for a,b,c in itertools.permutations(range(n),3):
    if a<b<c:
        for cyc in ((a,b,c),):
            e=[Jr[cyc[1],cyc[0]],Jr[cyc[2],cyc[1]],Jr[cyc[0],cyc[2]]]
            if all(v!=0 for v in e) and np.prod(np.sign(e))<0: print('negative 3-cycle:',[names[keep[i]] for i in cyc],e)
