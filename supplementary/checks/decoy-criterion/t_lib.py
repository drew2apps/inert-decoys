import sys, random; sys.path.insert(0,'.')
from checklib import *
import numpy as np, flint
rng=random.Random(5)
for t in range(200):
    n=rng.randint(1,7)
    A=[[Fr(rng.randint(-5,5),rng.randint(1,4)) for _ in range(n)] for _ in range(n)]
    p=berkowitz(A)
    q=flint.fmpq_mat(n,n,[flint.fmpq(e.numerator,e.denominator) for r in A for e in r]).charpoly().coeffs()
    assert [Fr(int(c.p),int(c.q)) for c in q]==p
bad=0
for t in range(3000):
    n=rng.randint(1,8)
    roots=[complex(rng.uniform(-3,1),0) for _ in range(n)]
    co=np.real(np.poly([r if i%3 else complex(r.real, rng.uniform(0,2)) for i,r in enumerate(roots)])) if False else None
    c=[Fr(rng.randint(-3,9)) for _ in range(n)]+[Fr(1)]
    stab=all(np.roots([float(x) for x in reversed(c)]).real< -1e-9)
    unst=any(np.roots([float(x) for x in reversed(c)]).real> 1e-9)
    h=hurwitz_ok(c)
    if (h and unst) or (stab and not h): bad+=1
print('berkowitz ok; hurwitz mismatches',bad)
