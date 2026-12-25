"""Second, independent evaluation of T0: Gauss-Legendre in q with E tracked by continuation, and in u directly."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from relax_B import *
mp.mp.dps = 25
def track(q0, q1, E0, nseg):
    """continuation of the E root from q0 to q1; returns list of (q,E)"""
    out = [(q0, E0)]; E = E0
    for j in range(1, nseg + 1):
        q = q0 + (q1 - q0)*j/nseg
        E = min(Eroots(q), key=lambda e: abs(e - E)); out.append((q, E))
    return out
def g_of(q, E):
    x = state(q, E); u = u_of(q, E); return kon*x['MpE']*(Zt - u) - koff*u, u
# fold data from relax_B2 output
qA, EA = mp.mpf('0.213906033107'), mp.mpf('2.88491979166')
qB, EB = mp.mpf('0.193186584641'), mp.mpf('1.40720668816')
qhB, qlA = mp.mpf('0.119748384'), mp.mpf('0.1014248993')
for nseg in (400, 1600):
    tot = []
    for (q0, q1, Estart) in [(qA, qhB, EA), (qB, qlA, EB)]:
        pts = track(q0, q1, Estart, nseg)
        # trapezoid in u of 1/g
        s = 0
        for (qa, Ea), (qb, Eb) in zip(pts, pts[1:]):
            ga, ua = g_of(qa, Ea); gb, ub = g_of(qb, Eb)
            # Simpson on the segment with midpoint
            qm = (qa + qb)/2; Em = min(Eroots(qm), key=lambda e: abs(e - (Ea + Eb)/2)); gm, um = g_of(qm, Em)
            # integrate 1/g du as function of q via Simpson: f(q) = u'(q)/g; approximate with (u values) quadratic interpolation
            # use trapezoid in u with three points (fine enough at this resolution)
            s += (um - ua)*(1/ga + 1/gm)/2 + (ub - um)*(1/gm + 1/gb)/2
        tot.append(s)
    print(nseg, [mp.nstr(t, 8) for t in tot], 'T0 =', mp.nstr(abs(tot[0]) + abs(tot[1]), 8))
