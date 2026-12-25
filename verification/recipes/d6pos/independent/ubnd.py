# Does Delta6(Q_{u,v}) degenerate on the boundary L = v r6 + u D6 -> 0+ ?  (evidence for certificate design)
import json, numpy as np, sympy as sp
m=json.load(open('mine_DFC_M.json'))
VARS=['hMp','hMpp','hE','hF','hME','hMpE','hMppF','hMpF','a','b']; S=sp.symbols(VARS)
fr=sp.lambdify(S,[sp.sympify(c) for c in m['r']],'numpy'); fD=sp.lambdify(S,[sp.sympify(c) for c in m['D']],'numpy')
rng=np.random.default_rng(5)
def H(c,k):
    n=len(c)-1
    M=np.array([[ (c[2*j-i] if 0<=2*j-i<=n else 0.0) for j in range(1,k+1)] for i in range(1,k+1)])
    return np.linalg.det(M)
out=[]
while len(out)<8:
    x=np.exp(rng.uniform(-2,2,10)); r=np.array(fr(*x)); D=np.array(fD(*x))
    if not D[6]<0<r[6]: continue
    u=np.exp(rng.uniform(-2,2)); row=[]
    for L in [1.0,1e-2,1e-4,1e-6,0.0,-1e-4]:
        v=(L*r[6]-u*D[6])/r[6]
        Q=np.concatenate([[0.0],r])+v*np.concatenate([r,[0.0]])+u*np.concatenate([D,[0.0]])
        d6=H(Q,6); sc=np.prod(np.abs(Q[:6]))**1 or 1
        ro=np.roots(Q); mn=np.min(np.abs(ro.real)/np.abs(ro))
        row.append((L,np.sign(d6),round(float(mn),8)))
    out.append(row)
for rw in out: print(rw)
