"""Arb certificate of a Hopf point on the titration branch (Liu's criterion; independent chart and code).

usage: python3 -I hopf_cert.py KON KD DGUESS [DELTA]
Method (Liu 1994 criterion, no eigenvectors):
  * Krawczyk enclosure of the steady state y over the D-interval [D*-delta, D*+delta] (and at
    the two endpoints separately), 400-bit Arb.
  * p(z) = det(zI - A) = z^9 + a1 z^8 + ... + a9 over the box; Hurwitz minors Delta_k.
  * Certified: a_i > 0 (all i), Delta_1..Delta_7 > 0 over the whole interval, Delta_8 of opposite
    signs at the two endpoints, d Delta_8/dD bounded away from 0 over the interval (forward-mode
    derivative through y(D), Faddeev-LeVerrier and the determinant).
  => exactly one D* in the interval with a simple pair +-i w, all other 7 eigenvalues Re<0,
     transversal crossing (Liu's theorem); crossing direction sign(dRe/dD) = -sign(dDelta_8/dD).
  * positivity of all 13 concentrations over the box.
"""
import sys, os, json
import flint
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen
import design_model as R
import cont

flint.ctx.prec = 1000
arb, Z = flint.arb, flint.arb(0)


def amat(L):
    return flint.arb_mat(L)


def tolist(M):
    return [[M[i, j] for j in range(M.ncols())] for i in range(M.nrows())]


def krawczyk(k, ymid, Dball, tot, r0=1e-30):
    """returns enclosure list of 9 arbs or None"""
    n = 9
    xm = gen.xof([arb(v) for v in ymid], Dball, tot, Z)
    Hm = gen.H(k, xm, Z)
    Am = amat(gen.A(k, gen.xof([arb(v.mid()) for v in ymid], arb(Dball.mid()), tot, Z), Z))
    Amid = amat([[Am[i, j].mid() for j in range(n)] for i in range(n)])
    Y = Amid.inv()
    Y = amat([[Y[i, j].mid() for j in range(n)] for i in range(n)])
    YH = Y * amat([[h] for h in Hm])
    rad = [max(abs(float(YH[i, 0].mid())) * 4 + float(YH[i, 0].rad()) * 4, r0, 1e-60 * abs(float(ymid[i].mid())) )for i in range(n)]
    for attempt in range(40):
        box = [arb(ymid[i].mid(), rad[i]) for i in range(n)]
        Ab = amat(gen.A(k, gen.xof(box, Dball, tot, Z), Z))
        Mm = amat([[arb(1 if i == j else 0) for j in range(n)] for i in range(n)]) - Y * Ab
        dv = amat([[box[i] - arb(ymid[i].mid())] for i in range(n)])
        K = [arb(ymid[i].mid()) - YH[i, 0] + (Mm * dv)[i, 0] for i in range(n)]
        if all(box[i].contains_interior(K[i]) for i in range(n)):
            return K
        rad = [max(rad[i] * 2, 2 * float(K[i].rad()) + abs(float(K[i].mid()) - float(ymid[i].mid())) * 2) for i in range(n)]
    return None


def polish(k, y, D, tot, it=8):
    y = [arb(v) for v in y]
    for _ in range(it):
        x = gen.xof(y, D, tot, Z)
        Hv = amat([[h] for h in gen.H(k, x, Z)])
        Am = amat(gen.A(k, x, Z))
        dy = Am.solve(Hv)
        y = [arb((y[i] - dy[i, 0]).mid()) for i in range(9)]
    return y


def charpoly_dual(A, dA):
    """Faddeev-LeVerrier with derivative: returns ([1,c1..cn],[0,dc1..dcn])"""
    n = A.nrows()
    I = amat([[arb(1 if i == j else 0) for j in range(n)] for i in range(n)])
    c, dc = [arb(1)], [arb(0)]
    M, dM = None, None
    for kk in range(1, n + 1):
        if kk == 1:
            M, dM = A, dA
        else:
            Mp = M + c[-1] * I; dMp = dM + dc[-1] * I
            M, dM = A * Mp, dA * Mp + A * dMp
        c.append(-M.trace() / kk); dc.append(-dM.trace() / kk)
    return c, dc


def hurwitz(a):
    n = len(a) - 1
    Hm = [[Z] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            idx = 2 * (i + 1) - (j + 1)
            if 0 <= idx <= n: Hm[i][j] = a[idx]
    return Hm


def minor(Hm, kk):
    return amat([[Hm[i][j] for j in range(kk)] for i in range(kk)]).det()


def dminor(Hm, dHm, kk):
    tot = Z
    for r in range(kk):
        rows = [[(dHm if i == r else Hm)[i][j] for j in range(kk)] for i in range(kk)]
        tot = tot + amat(rows).det()
    return tot


def certify(kon, Kd, Dg, delta, tot=R.TOT, verbose=True):
    k = gen.kvec(kon, Kd, arb)
    m = R.Model(kon, Kd, tot)
    # float seed from my own continuation (natural parameter is safe: no fold here)
    br = cont.run(kon, Kd, Dg * 0.98, 5.0)
    P = [p for p in br[0]['pts'] if 'ev' in p]
    y0, _ = cont.newton_y(m, np.array(P[-1]['y']), Dg, tol=1e-14)
    ym = polish(k, list(y0), arb(Dg), tot)

    def d8sign(Dv):
        yp = polish(k, [v.mid() for v in ym], arb(Dv), tot)
        yb = krawczyk(k, yp, arb(Dv), tot)
        xe = gen.xof(yb, arb(Dv), tot, Z)
        ae = [arb(1)] + [v for v in charpoly_dual(amat(gen.A(k, xe, Z)), amat(gen.A(k, xe, Z)))[0][1:]]
        d8 = minor(hurwitz(ae), 8)
        return 1 if bool(d8 > 0) else (-1 if bool(d8 < 0) else 0)
    # own bracket of D* by bisection on the certified sign of Delta_8 (starting at +-1e-3 nM)
    a_, b_ = flint.arb(Dg) - flint.arb('1e-3'), flint.arb(Dg) + flint.arb('1e-3')
    a_, b_ = a_.mid(), b_.mid()
    sa, sb = d8sign(a_), d8sign(b_)
    assert sa * sb == -1, (sa, sb)
    while float(b_ - a_) > delta:
        c_ = ((a_ + b_) / 2).mid()
        sc = d8sign(c_)
        if sc == sa: a_ = c_
        elif sc == -sa: b_ = c_
        else: break
    Dlo, Dhi = arb(a_), arb(b_)
    Dint = arb(((a_ + b_) / 2).mid(), float((b_ - a_) / 2) * (1 + 1e-9))
    out = dict(kon=kon, Kd=Kd, D_lo=a_.str(25), D_hi=b_.str(25))
    res = {}
    for name, Db in [('lo', Dlo), ('hi', Dhi), ('int', Dint)]:
        yp = polish(k, [v.mid() for v in ym], arb(Db.mid()), tot)
        yb = krawczyk(k, yp, Db, tot)
        if yb is None:
            out['error'] = 'krawczyk failed on ' + name; return out
        res[name] = yb
    # over the interval box
    yb = res['int']
    xb = gen.xof(yb, Dint, tot, Z)
    out['positivity'] = all(bool(v > 0) for v in xb)
    out['min_conc_lower'] = min(float(v.mid()) - float(v.rad()) for v in xb)
    Ab = amat(gen.A(k, xb, Z))
    HDv = amat([[h] for h in gen.HD(k, xb, Z)])
    dydD = Ab.solve(HDv)
    dydD = [-dydD[i, 0] for i in range(9)]
    dxdD = gen.xof(dydD, Z, [Z, Z, Z], Z)   # E dy/dD + e_Z
    dxdD[R.I['Z']] = dxdD[R.I['Z']] + 1
    dAb = amat(gen.A(k, dxdD, Z, linear_only=True))
    a, da = charpoly_dual(Ab, dAb)
    # cross-check the FL coefficients against Arb's own charpoly
    cp = Ab.charpoly()
    out['FL_vs_arb_charpoly_overlap'] = all(a[i].overlaps(arb(cp.coeffs()[9 - i])) for i in range(10))
    out['a_positive'] = all(bool(v > 0) for v in a[1:])
    Hm, dHm = hurwitz(a), hurwitz(da)
    mins = [minor(Hm, kk) for kk in range(1, 9)]
    out['Delta1_7_positive'] = all(bool(mins[kk] > 0) for kk in range(7))
    out['Delta_1_7_lower'] = ['%.3e' % (float(mm.mid()) - float(mm.rad())) for mm in mins[:7]]
    dD8 = dminor(Hm, dHm, 8)
    out['dDelta8_dD'] = dD8.str(6)
    out['dDelta8_excl0'] = bool(dD8 > 0) or bool(dD8 < 0)
    # Delta_8 at the endpoints
    for name, Db in [('lo', Dlo), ('hi', Dhi)]:
        xe = gen.xof(res[name], Db, tot, Z)
        ae = [arb(1)] + [v for v in charpoly_dual(amat(gen.A(k, xe, Z)), amat(gen.A(k, xe, Z)))[0][1:]]
        d8 = minor(hurwitz(ae), 8)
        out['Delta8_' + name] = d8.str(6)
        out['Delta8_%s_sign' % name] = 1 if bool(d8 > 0) else (-1 if bool(d8 < 0) else 0)
    out['sign_change'] = out['Delta8_lo_sign'] * out['Delta8_hi_sign'] == -1
    out['CERTIFIED_simple_transversal_Hopf'] = bool(out['positivity'] and out['a_positive'] and out['Delta1_7_positive']
                                                   and out['dDelta8_excl0'] and out['sign_change'])
    out['crossing'] = 'destabilising (dRe/dD>0)' if float(dD8.mid()) < 0 else 'restabilising (dRe/dD<0)'
    if verbose:
        for kk, v in out.items(): print('   %-34s %s' % (kk, v))
    return out


if __name__ == '__main__':
    kon, Kd, Dg = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3])
    delta = float(sys.argv[4]) if len(sys.argv) > 4 else 1e-6
    print('== cert kon=%g Kd=%g D in [%r, %r]' % (kon, Kd, Dg - delta, Dg + delta))
    o = certify(kon, Kd, Dg, delta)
    print('RESULT', o.get('CERTIFIED_simple_transversal_Hopf'))
