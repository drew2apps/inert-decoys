# Evidence for the one-parameter reformulation (S2'): on D6<0<r6, with P' = (r6*D - D6*r)/lam (degree 5),
# the pencil r - t*P' (t>0) has no root iw, w>0.  Reports min normalized Delta5 and near-imaginary roots.
import json, numpy as np, sympy as sp, sys
seed=int(sys.argv[1]); N=int(sys.argv[2]); SC=float(sys.argv[3])
m=json.load(open('mine_DFC_M.json'))
VARS=['hMp','hMpp','hE','hF','hME','hMpE','hMppF','hMpF','a','b']; S=sp.symbols(VARS)
fr=sp.lambdify(S,[sp.sympify(c) for c in m['r']],'numpy'); fD=sp.lambdify(S,[sp.sympify(c) for c in m['D']],'numpy')
D6e=sp.sympify(m['D'][6]); c1=sp.diff(D6e,S[4]); c0=sp.expand(D6e-S[4]*c1); fc=sp.lambdify(S,[c0,c1],'numpy')
rng=np.random.default_rng(seed)
def hurw5(c):
    M=np.zeros((5,5))
    for i in range(1,6):
        for j in range(1,6):
            k=2*j-i; M[i-1,j-1]=c[k] if 0<=k<=6 else 0
    # scale-free sign: det after row/col balancing
    return np.linalg.slogdet(M)
cls={}; n=0; negD5=0; near=0; Drn=0
for _ in range(N):
    lx=rng.uniform(-SC,SC,10)
    if rng.random()<0.5:
        x=np.exp(lx); c0v,c1v=fc(*x)
        if c0v<0: lx[4]=np.log(-c0v*(1-10**rng.uniform(-8,-0.01))/c1v)
    x=np.exp(lx); r=np.array(fr(*x),float); D=np.array(fD(*x),float)
    if not (D[6]<0<r[6]): continue
    n+=1
    Pst=r[6]*D-D[6]*r; Pp=Pst[:-1]   # coefficients of lam^5..lam^0 of P' (Pst[6]=0)
    assert abs(Pst[6])<=1e-9*abs(r[6]*D[6])+1e-300
    for t in np.geomspace(1e-6,1e6,25)*r[6]/max(Pp[-1],1e-300):
        Q=r-t*np.concatenate([[0.0],Pp])
        s,ld=hurw5(Q)
        if s<=0:
            negD5+=1
            big=t>r[6]/Pp[-1]
            H=lambda k: np.linalg.det(np.array([[ (Q[2*j-i] if 0<=2*j-i<=6 else 0) for j in range(1,k+1)] for i in range(1,k+1)]))
            key=(big, H(3)>0, H(4)>0)
            cls[key]=cls.get(key,0)+1
        ro=np.roots(Q); ro=ro[np.abs(ro)>0]
        if np.any((np.abs(ro.real)<1e-7*np.abs(ro))&(np.abs(ro.imag)>0)): near+=1
print(cls); print('states',n,'pencil points',25*n,'Delta5<=0 (float):',negD5,'near-imaginary roots:',near)
