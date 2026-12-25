# Exact coefficient-sign facts used by the leaf-III chain (own build)
import sys; sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import build
a, r, D, R1, Dh = build.build()
def info(name, p):
    cs = p.coeffs(); print('%-10s terms %8d  neg %d  zero-poly %s' % (name, len(cs), sum(1 for c in cs if c < 0), p.is_zero()))
info('R1_1', R1[1]); info('R1_2', R1[2]); info('D2hat', Dh[2])
for k in range(1,6): info('R1_%d'%k, R1[k]); info('Dh_%d'%k, Dh[k])
H3R = R1[2]*R1[3]*R1[4] - R1[1]*R1[4]**2 - R1[2]**2*R1[5]; info('H3(R1)', H3R)
H3h = Dh[2]*Dh[3]*Dh[4] - Dh[4]**2 - Dh[2]**2*Dh[5]; info('H3hat', H3h)
print('R1_1 =', R1[1])
T1 = Dh[2]*R1[4] - R1[2]*Dh[4]; V3 = R1[3]*Dh[2] - 2*R1[1]*Dh[4]; info('T1', T1); info('V3', V3)
# convexity argument pieces: V3 == 2 R1_1 D2 (v - z) means V3*... identity: 2*R1_1*D2*(R1_3/(2R1_1) - D4/D2) = R1_3 D2 - 2 R1_1 D4
# R1_2^2 * R1e(z1) = -H3(R1):
lhs = R1[1]*R1[4]**2 - R1[3]*R1[4]*R1[2] + R1[5]*R1[2]**2
print('R1_2^2 R1e(z1) == -H3(R1):', lhs == -H3R)
# affinity of the reduction objects of Lemma B.8 in c2 (symbolic, 15 vars)
c2='c2'
for k in range(1,7): assert r[k].derivative(c2).derivative(c2).is_zero()
print('r_1..r_6 affine in c2: True; D_k/(c0+c2) free of c2: True (asserted in build)')
# dR1/dc2 sign facts used in Lemma affb: d r2/db = R1_2 >= 0 (coefficientwise)
