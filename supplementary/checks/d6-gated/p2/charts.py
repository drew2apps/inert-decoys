# Piecewise exact charts of {D6 > 0} (X = M in DFC), covering it up to a null set:
#   D6/(a^3b^3) = c0 + hME*c1, c1 > 0 coefficientwise, c0 = hMpE*hMpF*e, e = hMp*hMppF*(hMpp-hE) - K2,
#   K2 = hE*hF*hMp + hE*hF*hMpp + hE*hMp*hMpp + hF*hMp*hMpp.
# P2 : e >= 0 (then D6 > 0 for all hME):      hMpp = hE + tau, hMppF = (K2 + w)/(hMp*tau)           (w >= 0)
# P1a: hMpp < hE (then e < 0):                 hE = hMpp + sig,  hME = (z - c0)/c1                    (z > 0)
# P1b: hMpp > hE, e < 0:                       hMpp = hE + tau,  hMppF = K2/(hMp*tau*(1+rho)), hME = (z - c0)/c1
import sympy as sp, pickle
def charts():
    v=dict((n,sp.Symbol(n)) for n in ['hM','hMp','hMpp','hE','hF','hME','hMpE','hMppF','hMpF','a','b','t'])
    tau,w,sig,z,rho=sp.symbols('tau w sig z rho')
    hE,hMp,hMpp,hF,hMppF,hMpE,hMpF,hME=v['hE'],v['hMp'],v['hMpp'],v['hF'],v['hMppF'],v['hMpE'],v['hMpF'],v['hME']
    K2=hE*hF*hMp+hE*hF*hMpp+hE*hMp*hMpp+hF*hMp*hMpp
    return {
     'P2': ({hMpp: hE+tau, hMppF: (K2.subs(hMpp,hE+tau)+w)/(hMp*tau)}, [tau,w]),
     'P1a':({hE: hMpp+sig}, [sig]),          # hME chart added below (needs c0, c1 after hE substitution)
     'P1b':({hMpp: hE+tau, hMppF: K2.subs(hMpp,hE+tau)/(hMp*tau*(1+rho))}, [tau,rho]),
    }, v, z
