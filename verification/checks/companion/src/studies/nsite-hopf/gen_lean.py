"""Generate CycleHopf.lean: kernel check of the two endpoints of an exact Hopf bracket for an n-site cycle.

At each endpoint: positive integer fluxes FL (scale L1) and concentrations XA (scale L2) with N.FL = 0, so XA/L2 is a
positive steady state for the positive rate constants k_r = (FL_r/L1)/(XA/L2)^{y_r}; c integer conservation vectors;
s * det(t L1 diag(XA) - L2 A) = t^c P(t) for t = 0..m (A = N diag(FL) Y^T), i.e. the reduced characteristic
polynomial is P up to a positive factor; all coefficients of P positive; Hurwitz determinants H_1..H_{d-2} of P
positive; H_{d-1} > 0 at the low endpoint and < 0 at the high endpoint. The two endpoints share N, Y, FL and differ
only in the M0 concentration (the one-parameter family of the paper). Positivity of H_1..H_{d-2}, a_d on the whole
bracket, simplicity of the crossing and Liu's theorem are checked/argued outside Lean (exact Sturm counts in Python).
Usage: python3 gen_lean.py cert_3site_irreversible.json > CycleHopf.lean
"""
import sys, json, math
from fractions import Fraction as Fr
sys.path.insert(0, __import__('os').path.dirname(__file__))
import nlib as L

def lcm(a, b): return a * b // math.gcd(a, b)

def endpoint(net, x, v, j, t):
    xx = list(x); xx[j] = 1 / Fr(t)
    L1 = 1
    for q in v: L1 = lcm(L1, Fr(q).denominator)
    L2 = 1
    for q in xx: L2 = lcm(L2, Fr(q).denominator)
    FL = [int(Fr(q) * L1) for q in v]; XA = [int(Fr(q) * L2) for q in xx]
    k = L.rates(net, xx, v)
    co = L.reduced(L.charpoly_full(L.jac(net, xx, k)), 3)   # monic, high -> low
    # Q(t) = det(t L1 diag XA - L2 A) = L1^m prod(XA) * charpoly(t * ... ) : charpoly_full(lambda) with lambda = t*L1/L2? no:
    # det(t L1 D - L2 A) = (L1^m prod XA) det(t I - (L2/L1) A D^-1) = (L1^m prod XA) chi(t) with chi(t) = det(tI - J).
    m = len(xx)
    scale = L1 ** m
    for a_ in XA: scale *= a_
    P = [Fr(c_) * scale for c_ in co][::-1]      # low -> high, still rational; clear denominators
    den = 1
    for q in P: den = lcm(den, q.denominator)
    Pint = [int(q * den) for q in P]
    g = 0
    for q in Pint: g = math.gcd(g, q)
    g = math.gcd(g, den)
    Pint = [q // g for q in Pint]
    # s * Q = t^c * Pint  with s = den / g  (Q = scale * chi = t^c * (P/1)) -> s*Q = t^c * Pint where s = den/g
    s_num, s_den = Fr(den, g).numerator, Fr(den, g).denominator
    assert s_den == 1
    Hm = L.hurwitz([Fr(c_) for c_ in co])[-2]
    return dict(FL=FL, L1=L1, XA=XA, L2=L2, P=Pint, s=s_num, sig=1 if Hm > 0 else -1)

def lean_list(l): return '[' + ', '.join(str(e) for e in l) + ']'

def main():
    d = json.load(open(sys.argv[1]))
    n = d['n']; rev = d['binding']; rev = 'all' if rev == 'all' else set(rev)
    net = L.nsite(n, rev)
    x = [Fr(d['concentrations'][s]) for s in net['sp']]
    v = [Fr(d['fluxes'][r[2]]) for r in net['rx']]
    j = net['idx']['M0']
    Y, N = L.matrices(net)
    Yt = [[Y[i][r] for i in range(len(net['sp']))] for r in range(len(net['rx']))]
    Zv = [[1 if s == 'E' or (s.endswith('E') and s != 'E') else 0 for s in net['sp']],
          [1 if s == 'F' or (s.endswith('F') and s != 'F') else 0 for s in net['sp']],
          [0 if s in ('E', 'F') else 1 for s in net['sp']]]
    Zcols = [net['idx']['E'], net['idx']['F'], net['idx']['M0']]
    lo = endpoint(net, x, v, j, Fr(d['bracket'][0])); hi = endpoint(net, x, v, j, Fr(d['bracket'][1]))
    tag = 'n' + d['case'].replace('site', 'Site').replace('_', '')
    print('import CycleHopfLib' if '--import' in sys.argv else '')
    print(f'namespace CHopf\n\n-- {d["case"]}: species {net["sp"]}\n-- reactions {[r[2] for r in net["rx"]]}')
    print(f'def N_{tag} : List (List Int) := {lean_list([lean_list(r) for r in N])}')
    print(f'def Yt_{tag} : List (List Int) := {lean_list([lean_list(r) for r in Yt])}')
    print(f'def Zv_{tag} : List (List Int) := {lean_list([lean_list(r) for r in Zv])}')
    for nm, e in (('lo', lo), ('hi', hi)):
        print(f'def {nm}_{tag} : Endpoint := {{ N := N_{tag}, Yt := Yt_{tag}, FL := {lean_list(e["FL"])}, L1 := {e["L1"]},'
              f' XA := {lean_list(e["XA"])}, L2 := {e["L2"]}, c := 3, s := {e["s"]}, P := {lean_list(e["P"])},'
              f' Zv := Zv_{tag}, Zcols := {lean_list(Zcols)} }}')
    print(f'theorem {tag}_lo_ok : checkEnd lo_{tag} ({lo['sig']}) = true := by decide +kernel')
    print(f'theorem {tag}_hi_ok : checkEnd hi_{tag} ({hi['sig']}) = true := by decide +kernel')
    assert lo['sig'] * hi['sig'] == -1
    print(f'theorem {tag}_family : sameFamily lo_{tag} hi_{tag} {j} = true := by decide +kernel')
    print('\nend CHopf')

if __name__ == '__main__': main()
