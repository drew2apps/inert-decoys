import sys; sys.path.insert(0, '.')
import cb
def sub0(p, i): return {m: c for m, c in p.items() if m[i] == 0}
def deriv(p, i):
    out = {}
    for m, c in p.items():
        if m[i]:
            mm = list(m); mm[i] -= 1; out[tuple(mm)] = out.get(tuple(mm), 0) + c * m[i]
    return out
def lin(V, terms):  # sum of variables
    out = {}
    for t in terms:
        m = [0] * len(V); m[V.index(t)] = 1; out[tuple(m)] = 1
    return out
def neg(p): return sum(c < 0 for c in p.values())
def report(net):
    V, a6 = cb.coeff(net, 6); _, a5 = cb.coeff(net, 5)
    iX = lambda s: V.index('h' + s)
    res = {}
    for X in ['MpE', 'MpF']:
        A = sub0(a6, iX(X)); res['a6|h_%s=0' % X] = (len(A), neg(A))
    for X, q in (('ME', ['hM', 'hE']), ('MppF', ['hMpp', 'hF'])):
        P = cb.padd(cb.pmul(lin(V, q), deriv(a6, iX(X))), sub0(a6, iX(X)), -1)
        res['ident_%s' % X] = (len(P), neg(P))
    # Lemma A5: f*(hM+hE+hME)*(hMpp+hF+hMppF)*a5 - a6*((hM+hE+hME)+f*(hMpp+hF+hMppF)) >= 0
    c1 = lin(V, ['hM', 'hE', 'hME']); c3 = lin(V, ['hMpp', 'hF', 'hMppF']); fp = lin(V, ['f'])
    L = cb.pmul(cb.pmul(fp, c1), cb.pmul(c3, a5)); Rr = cb.pmul(a6, cb.padd(c1, cb.pmul(fp, c3)))
    P = cb.padd(L, Rr, -1); res['A5'] = (len(P), neg(P))
    # negative monomials of a6 contain both hMpE and hMpF
    negm = [m for m, c in a6.items() if c < 0]
    res['a6neg'] = (len(negm), all(m[iX('MpE')] and m[iX('MpF')] for m in negm))
    return res
if __name__ == '__main__':
    print(report(sys.argv[1]))
