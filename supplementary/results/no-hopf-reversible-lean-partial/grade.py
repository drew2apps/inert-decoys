import sys,os,sympy as sp
sys.path.insert(0,'../no-hopf-reversible-certificate')
from nhr_core import build_c
nn,ctx,cs,P5,P6,c,_,_=build_c(verbose=False)
rows=[]
for k in range(1,7):
    for m in cs[k].monoms(): rows.append(list(m)+[-k])
for k,P in ((5,P5),(6,P6)):
    for m in P.monoms(): rows.append(list(m)+[-k])
M=sp.Matrix(rows)
ns=M.nullspace()
print(nn); 
for v in ns: print(list(v.T))
for k in range(1,7):
    mx=[max(m[i] for m in cs[k].monoms()) for i in range(14)]
    print('c',k,len(cs[k]),'maxdeg',mx)
for nm,P in (('P5',P5),('P6',P6)):
    print(nm,[max(m[i] for m in P.monoms()) for i in range(14)])
