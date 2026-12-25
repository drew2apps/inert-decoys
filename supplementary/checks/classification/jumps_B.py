import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from relax_B import state, names
import mpmath as mp, numpy as np
from scipy.integrate import solve_ivp
k1,k2,k3,k4,k5,k6,k7,k8 = 2,1,1,.25,.5,.125,16,4
def core(t,y):
    M,Mp,Mpp,E,F,ME,MpE,MppF,MpF=y
    v1,v2,v3,v4=k1*M*E,k2*ME,k3*Mp*E,k4*MpE; v5,v6,v7,v8=k5*Mpp*F,k6*MppF,k7*Mp*F,k8*MpF
    return [v8-v1, v2-v3+v6-v7, v4-v5, -v1+v2-v3+v4, -v5+v6-v7+v8, v1-v2, v3-v4, v5-v6, v7-v8]
for lab,q,E,sgn in [('upper fold A, u->u+d',mp.mpf('0.213906033107'),mp.mpf('2.88491979166'),+1),('lower fold B, u->u-d',mp.mpf('0.193186584641'),mp.mpf('1.40720668816'),-1)]:
    x=state(q,E); y=np.array([float(x[s]) for s in names])
    for d in (1e-4,1e-3,1e-2):
        y0=y.copy(); y0[6]-=sgn*d
        s=solve_ivp(core,(0,1e5),y0,method='LSODA',rtol=1e-11,atol=1e-14)
        yf=s.y[:,-1]; tj=s.t[np.argmax(np.abs(s.y[2]-y[2])>0.5*abs(yf[2]-y[2]))]
        print(lab,'d',d,'Mpp %.5f -> %.5f'%(y[2],yf[2]),'|f| %.1e'%np.linalg.norm(core(0,yf)),'t_half %.0f'%tj)
