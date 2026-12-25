"""Independent simulation of DFC + inert decoy on MpE, (kon,koff)=eps*(1/148,1/74), Ztot=16. Period by Mpp up-crossings of 1."""
import numpy as np, sys, time
from scipy.integrate import solve_ivp
k1,k2,k3,k4,k5,k6,k7,k8 = 2,1,1,.25,.5,.125,16,4
def rhs(t, y, eps):
    M,Mp,Mpp,E,F,ME,MpE,MppF,MpF,C = y
    Z = 16.0 - C
    v1,v2,v3,v4 = k1*M*E, k2*ME, k3*Mp*E, k4*MpE
    v5,v6,v7,v8 = k5*Mpp*F, k6*MppF, k7*Mp*F, k8*MpF
    w = eps*(MpE*Z/148 - C/74)
    return [v8-v1, v2-v3+v6-v7, v4-v5, -v1+v2-v3+v4, -v5+v6-v7+v8, v1-v2, v3-v4-w, v5-v6, v7-v8, w]
eps = float(sys.argv[1]); nper = float(sys.argv[2])
y0 = [1,.25,1.05,2,1,4,2,4,1,8.0]; y0[0] -= .05
T = nper*85/eps
t0 = time.time()
s = solve_ivp(rhs, (0,T), y0, args=(eps,), method='LSODA', rtol=1e-10, atol=1e-13, dense_output=True)
t = np.linspace(0, T, int(4e6)); Y = s.sol(t); Mpp = Y[2]
up = np.where((Mpp[:-1] < 1) & (Mpp[1:] >= 1))[0]
# refine crossing times linearly
tc = t[up] + (1 - Mpp[up])*(t[up+1]-t[up])/(Mpp[up+1]-Mpp[up])
P = np.diff(tc)*eps
late = t > T/3
print('eps', eps, 'periods*eps', np.round(P, 4).tolist(), 'Mpp range late', Mpp[late].min(), Mpp[late].max(),
      'u range late', Y[9][late].min(), Y[9][late].max(), 'cpu', round(time.time()-t0,1), 'status', s.status)
