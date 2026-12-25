# Independent recomputation of eps0 from the §2 formula (written from THEOREM_EXPLICIT.md text, not formula.py)
from fractions import Fraction as F
def eps0(a,b,k,S,c):
    A=[F(x)*S for x in a]; k1,k2,l2,l1=[F(x) for x in k]; b=[F(x) for x in b]
    kap1,kap2,lam2,lam1=b[0]+k1,b[1]+k2,b[2]+l2,b[3]+l1
    K1,K2,L2,L1=kap1/A[0],kap2/A[1],lam2/A[2],lam1/A[3]
    kap=min(kap1,kap2,lam1,lam2); kb=max(k1,k2,c*l1,c*l2); Ab=max(A)
    s0=1/K1+1/K2; s2=1/K2; t0=1/L1; t2=1/L2+1/L1; Sig=s0+s2+t0+t2
    ZE=1+max(1/K1,1/K2); ZF=1+max(1/L1,1/L2)
    beta=(k1/K1+k2/K2)/ZE**2+c*(l1/L1+l2/L2)/ZF**2
    rho=4*(1+c)*Ab+2*kb*Sig; e=6*(1+c)*Ab+2*kb*Sig; d=2*kb*max(s0+t0,s2+t2)
    q1=4*kb*((s0+s2)**2+(t0+t2)**2)+2*e*Sig; qh=2*Ab*rho/kap+q1
    e1=kap/(d+e+2*kb+(kb/beta)*qh); e2=2*kap/(2*e+qh)
    return min(e1,e2),e1,e2,dict(beta=beta,rho=rho,e=e,d=d,q1=q1,qh=qh,kap=kap,kb=kb,Ab=Ab)
F_=F
r=eps0((2,1,F(1,2),16),(0,0,0,0),(1,F(1,4),F(1,8),4),F(85,4),F(3,8))
print('paper',r[0],float(r[0]),'SF',float(r[1]),'FF',float(r[2])); print({k:float(v) for k,v in r[3].items()})
print('mild',eps0((1,1,1,1),(1,1,1,1),(1,1,1,1),1,1)[0])
uA=F(8685742456,10**9)
print('fold',float(eps0((2,1,F(1,2),16),(0,0,0,0),(1,F(1,4),F(1,8),4),F(85,4)-uA,6/(16-uA))[0]))
