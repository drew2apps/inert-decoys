"""Expands Vassena's (4.10) T = P5 D4 - P6 B1+ - N5 B2+ and the other
inputs of his Lemma 4.4 / Lemma 5.7 on NINE_R's steady-state set (parametrization of nhr_core.py), exactly.
Run: python3 -I nhr_T.py (needs nhr_c.pkl from nhr_core.py). Exit code 0 iff every listed polynomial has no
negative coefficient."""
import flint, pickle, time, sys, resource
d = pickle.load(open('nhr_c.pkl', 'rb')); nn = d['nn']
ctx = flint.fmpz_mpoly_ctx.get(nn, 'lex')
L = lambda D: ctx.from_dict(D)
c = [L(x) for x in d['c']]; P5 = L(d['P5']); P6 = L(d['P6'])
c0, c1, c2, c3, c4, c5, c6 = c
assert c0 == 1
N5 = P5 - c5; N6 = P6 - c6
t0 = time.time(); bad = []
def info(nm, P):
    cf = P.coeffs(); neg = sum(1 for x in cf if x < 0)
    if neg: bad.append(nm)
    print(f'{nm}: terms {len(cf)}, negative {neg}   [{time.time()-t0:.1f}s, maxrss {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024} MB]', flush=True)
    return P
info('N5', N5); info('N6', N6); info('P5', P5); info('P6', P6)
info('N6P5-N5P6', N6*P5 - N5*P6)
D2 = info('D2', c1*c2 - c3)
D3 = info('D3', c3*D2 - c1**2*c4 + c1*c5)
D4 = info('D4', c4*(D3 - c1*c5) - c5*(c2*D2 - 2*c1*c4) - c5**2 + c1*c6*D2)
B1 = info('B1+', c3*D3 - c1*c5*D2 + c1**3*c6)
B2 = info('B2+', P5*(c2*D2 - 2*c1*c4 + P5 + c5) - c1*P6*(c1*c2 - 2*c3))
del c2, c3
X = P5*D4; X -= P6*B1; del B1
X -= N5*B2
T = info('T', X)
if '--save' in sys.argv:
    pickle.dump({'T': dict(zip(T.monoms(), map(int, T.coeffs())))}, open('nhr_T.pkl', 'wb'))
print('NEGATIVE in:', bad if bad else 'none'); sys.exit(1 if bad else 0)
