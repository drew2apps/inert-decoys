"""Independent recomputation: folds and T0 from the raw mass-action network, mpmath, no use of model.py.
Species order: M,Mp,Mpp,E,F,ME,MpE,MppF,MpF ; slow u = MpEZ, Z = 16-u."""
import os as _os
_HERE = _os.path.dirname(_os.path.abspath(__file__))
_STUDY = _os.environ.get('STUDY_DIR', _os.path.join(_HERE, '..', '..', 'studies', 'certified-cycle'))

import mpmath as mp
mp.mp.dps = 40
k = [mp.mpf(2),1,1,mp.mpf(1)/4,mp.mpf(1)/2,mp.mpf(1)/8,16,4]
ST, KT, FT = mp.mpf(85)/4, mp.mpf(16), mp.mpf(6)
def core(x):
    M,Mp,Mpp,E,F,ME,MpE,MppF,MpF = x
    v = [k[0]*M*E, k[1]*ME, k[2]*Mp*E, k[3]*MpE, k[4]*Mpp*F, k[5]*MppF, k[6]*Mp*F, k[7]*MpF]
    return [-v[0]+v[7], v[1]-v[2]+v[5]-v[6], v[3]-v[4], -v[0]+v[1]-v[2]+v[3], -v[4]+v[5]-v[6]+v[7],
            v[0]-v[1], v[2]-v[3], v[4]-v[5], v[6]-v[7]]
def eqs(x, u):
    """6 independent core steady-state eqs + 3 conservation laws (totals reduced by u)."""
    M,Mp,Mpp,E,F,ME,MpE,MppF,MpF = x
    f = core(x)
    return [f[1], f[2], f[5], f[6], f[7], f[8],
            M+Mp+Mpp+ME+MpE+MppF+MpF - (ST-u), E+ME+MpE - (KT-u), F+MppF+MpF - FT]
def jac9(x):
    return mp.matrix([[mp.diff(lambda t: core([x[j] if j!=i else t for j in range(9)])[r], x[i]) for i in range(9)] for r in range(9)])
def g(x,u): return x[6]*(16-u)/148 - u/74
# fold: steady state + det of reduced Jacobian = 0 ; reduced Jacobian = Jacobian of eqs wrt x (9x9, includes conservation rows)
def F_aug(*z):
    x = list(z[:9]); u = z[9]
    Jr = mp.matrix(9,9)
    for i in range(9):
        for r in range(9):
            Jr[r,i] = mp.diff(lambda t: eqs([x[j] if j!=i else t for j in range(9)], u)[r], x[i])
    return eqs(x,u) + [mp.det(Jr)]
def ss(u, x0):
    return list(mp.findroot(lambda *x: eqs(list(x), u), x0))
if __name__ == '__main__':
    import itertools, random
    random.seed(1)
    # sample steady states at u=8 by multistart
    sols=[]
    for trial in range(200):
        x0=[mp.mpf(random.uniform(0.01,6)) for _ in range(9)]
        try: s=ss(mp.mpf(8),x0)
        except Exception: continue
        if all(v>0 for v in s) and not any(max(abs(a-b) for a,b in zip(s,t))<1e-20 for t in sols): sols.append(s)
    print('u=8 positive steady states:', len(sols), sorted([mp.nstr(s[2],12) for s in sols]))
    import json; json.dump([[str(v) for v in s] for s in sols], open(_os.path.join(_HERE, 'ss8.json'),'w'))
