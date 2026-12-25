# DFC_R network data, typed again for the leaf (III) checks (no other code of this package is imported).
SPECIES = ['M','Mp','Mpp','E','F','ME','MpE','MppF','MpF']
# reactions: (reactants, products, flux expression as dict c-index -> coeff)
REACT = [
 ({'M':1,'E':1},{'ME':1},{0:1,2:1}),   # M+E -> ME        binding flux c0+c2
 ({'ME':1},{'M':1,'E':1},{2:1}),       # ME -> M+E        unbinding c2
 ({'ME':1},{'Mp':1,'E':1},{0:1}),      # ME -> Mp+E       cat c0
 ({'Mp':1,'E':1},{'MpE':1},{1:1,3:1}), # Mp+E -> MpE      c1+c3
 ({'MpE':1},{'Mp':1,'E':1},{3:1}),     # unbinding c3
 ({'MpE':1},{'Mpp':1,'E':1},{1:1}),    # cat c1
 ({'Mpp':1,'F':1},{'MppF':1},{1:1,4:1}),# Mpp+F -> MppF  c1+c4
 ({'MppF':1},{'Mpp':1,'F':1},{4:1}),   # unbinding c4
 ({'MppF':1},{'Mp':1,'F':1},{1:1}),    # cat c1
 ({'Mp':1,'F':1},{'MpF':1},{0:1,5:1}), # Mp+F -> MpF   c0+c5
 ({'MpF':1},{'Mp':1,'F':1},{5:1}),     # unbinding c5
 ({'MpF':1},{'M':1,'F':1},{0:1}),      # cat c0
]
def stoich():
    n=len(SPECIES); N=[[0]*len(REACT) for _ in range(n)]; Y=[[0]*n for _ in REACT]
    for r,(re,pr,fl) in enumerate(REACT):
        for s,v in re.items(): N[SPECIES.index(s)][r]-=v; Y[r][SPECIES.index(s)]+=v
        for s,v in pr.items(): N[SPECIES.index(s)][r]+=v
    return N,Y
def check_steady():
    # N v = 0 for every c (each c-direction separately)
    N,Y=stoich()
    for ci in range(6):
        v=[fl.get(ci,0) for (_,_,fl) in REACT]
        for i in range(len(SPECIES)):
            assert sum(N[i][r]*v[r] for r in range(len(REACT)))==0,(ci,i)
    return True
def A_entries():
    """-A where J = A diag(h), A = N diag(v) Y^T. Returns 9x9 list of dicts c-index->int (linear forms)."""
    N,Y=stoich(); n=len(SPECIES)
    out=[[dict() for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(n):
            for r,(re,pr,fl) in enumerate(REACT):
                k=N[i][r]*Y[r][j]
                if k:
                    for ci,cv in fl.items(): out[i][j][ci]=out[i][j].get(ci,0)-k*cv
    return out
