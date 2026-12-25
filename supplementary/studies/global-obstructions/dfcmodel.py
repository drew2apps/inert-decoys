"""DFC (sequential distributive, irreversible catalysis, mass action), reversible or irreversible binding.
Species: 0 M,1 Mp,2 Mpp,3 E,4 F,5 ME,6 MpE,7 MppF,8 MpF.  Rates p = (a1,b1,k1,a2,b2,k2,a3,b3,l2,a4,b4,l1)."""
import numpy as np, itertools
R = [({0:1,3:1},{5:1}),({5:1},{0:1,3:1}),({5:1},{1:1,3:1}),
     ({1:1,3:1},{6:1}),({6:1},{1:1,3:1}),({6:1},{2:1,3:1}),
     ({2:1,4:1},{7:1}),({7:1},{2:1,4:1}),({7:1},{1:1,4:1}),
     ({1:1,4:1},{8:1}),({8:1},{1:1,4:1}),({8:1},{0:1,4:1})]
NS, NR = 9, 12
N = np.zeros((NS,NR))
for j,(a,b) in enumerate(R):
    for s,c in a.items(): N[s,j]-=c
    for s,c in b.items(): N[s,j]+=c
L = np.array([[1,1,1,0,0,1,1,1,1],[0,0,0,1,0,1,1,0,0],[0,0,0,0,1,0,0,1,1]],float)
assert np.allclose(L@N,0)
U_,_,_ = np.linalg.svd(N); Q = U_[:,:6]
def rates(x,p):
    return np.array([p[j]*np.prod([x[s]**c for s,c in R[j][0].items()]) for j in range(NR)])
def f(x,p): return N@rates(x,p)
def jac(x,p):
    D=np.zeros((NR,NS))
    for j,(a,_) in enumerate(R):
        for s in a: D[j,s]=p[j]*np.prod([x[t] for t in a if t!=s])
    return N@D
def jr(x,p): return Q.T@jac(x,p)@Q
def steady(Mp,E,F,p):
    """positive steady state parametrised by free (Mp,E,F)."""
    a1,b1,k1,a2,b2,k2,a3,b3,l2,a4,b4,l1 = p
    K1=(b1+k1)/a1; K2=(b2+k2)/a2; L2=(b3+l2)/a3; L1=(b4+l1)/a4
    MpE=Mp*E/K2; MpF=Mp*F/L1
    ME=l1*MpF/k1; M=ME*K1/E
    MppF=k2*MpE/l2; Mpp=MppF*L2/F
    return np.array([M,Mp,Mpp,E,F,ME,MpE,MppF,MpF])
def compound2(A):
    n=A.shape[0]; P=list(itertools.combinations(range(n),2)); m=len(P); C=np.zeros((m,m))
    for a,(i,j) in enumerate(P):
        for b,(q,r) in enumerate(P):
            if (i,j)==(q,r): C[a,b]=A[i,i]+A[j,j]
            elif i==q: C[a,b]=A[j,r]
            elif j==r: C[a,b]=A[i,q]
            elif i==r: C[a,b]=-A[j,q]
            elif j==q: C[a,b]=-A[i,r]
    return C
