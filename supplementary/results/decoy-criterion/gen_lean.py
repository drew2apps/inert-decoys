"""Generate HopfWitness.lean from witness_*.json (untrusted generator; Lean's kernel does the checking).
 python3 gen_lean.py NET:X [NET:X ...] > HopfWitness.lean
"""
import json, sys
from fractions import Fraction as Fr
from math import gcd
from functools import reduce

HEAD = r'''/-!
Lean core only: no Mathlib, no native_decide, no sorry.

# Exact imaginary eigenvalue pair of a mass-action Jacobian (integer certificate)

Network: `N` (rows = species, columns = reactions, net change) and `Yt` (per reaction, reactant exponents per
species). A certificate gives positive concentrations `x_j = XA_j / L2`, positive reaction fluxes
`fl_r = FL_r / L1` with `N * fl = 0`, a frequency `w = wn / wd > 0` and integer vectors `UT`, `VT`.
The rate constants are `k_r = fl_r / prod_j x_j ^ Yt_r_j > 0`, so `x` is a positive steady state of the mass-action
system with these constants, and its Jacobian is `J = N * diag(fl) * Yt^T * diag(1/x)`.
With `u_j = x_j * UT_j`, `v_j = x_j * VT_j`, `check` verifies in integer arithmetic that
`J u = -w v`, `J v = w u`, `u != 0`, i.e. `J (u + i v) = i w (u + i v)`: `+-i w` are eigenvalues of `J`.
The last sentence (from the integer identities to the eigenvalue statement) is elementary and NOT proved in Lean;
the kernel checks `check c = true`.
-/
namespace QDecoy
def dotI (a b : List Int) : Int := (List.zipWith (· * ·) a b).foldl (· + ·) 0
/-- `N * (FL ∘ (Yt^T t))` -/
def act (N : List (List Int)) (Yt : List (List Nat)) (FL t : List Int) : List Int :=
  let g : List Int := List.zipWith (fun f y => f * dotI (y.map Int.ofNat) t) FL Yt
  N.map (fun Ni => dotI Ni g)
structure Cert where
  N : List (List Int)
  Yt : List (List Nat)
  FL : List Int
  L1 : Int
  XA : List Int
  L2 : Int
  wn : Int
  wd : Int
  UT : List Int
  VT : List Int
def check (c : Cert) : Bool :=
  c.FL.all (fun a => a > 0) && c.XA.all (fun a => a > 0) && c.L1 > 0 && c.L2 > 0 && c.wn > 0 && c.wd > 0
    && c.N.length == c.XA.length && c.UT.length == c.XA.length && c.VT.length == c.XA.length
    && c.N.all (fun Ni => Ni.length == c.FL.length) && c.Yt.length == c.FL.length
    && c.Yt.all (fun y => y.length == c.XA.length)
    && (c.N.map (fun Ni => dotI Ni c.FL)).all (fun a => a == 0)
    && (act c.N c.Yt c.FL c.UT).map (fun a => c.wd * c.L2 * a)
        == (List.zipWith (· * ·) c.XA c.VT).map (fun a => -(c.wn * c.L1 * a))
    && (act c.N c.Yt c.FL c.VT).map (fun a => c.wd * c.L2 * a)
        == (List.zipWith (· * ·) c.XA c.UT).map (fun a => c.wn * c.L1 * a)
    && c.UT.any (fun a => a != 0)
'''

lcm = lambda L: reduce(lambda a, b: a * b // gcd(a, b), L, 1)


def data(w):
    sp, rx = w['species'], w['reactions']
    ix = {s: i for i, s in enumerate(sp)}
    N = [[0] * len(rx) for _ in sp]
    Yt = [[0] * len(sp) for _ in rx]
    for j, (a, b) in enumerate(rx):
        for s in a.split('+'):
            N[ix[s]][j] -= 1
            Yt[j][ix[s]] += 1
        for s in b.split('+'):
            N[ix[s]][j] += 1
    x = [Fr(e) for e in w['x']]
    fl = []
    for r, k in enumerate(w['k']):
        f = Fr(k)
        for j, e in enumerate(Yt[r]):
            f *= x[j] ** e
        fl.append(f)
    L1, L2 = lcm([f.denominator for f in fl]), lcm([e.denominator for e in x])
    ut = [Fr(a) / xj for a, xj in zip(w['u'], x)]
    vt = [Fr(a) / xj for a, xj in zip(w['v'], x)]
    L3 = lcm([e.denominator for e in ut + vt])
    om = Fr(w['omega'])
    return dict(N=N, Yt=Yt, FL=[int(f * L1) for f in fl], L1=L1, XA=[int(e * L2) for e in x], L2=L2,
                wn=om.numerator, wd=om.denominator, UT=[int(e * L3) for e in ut], VT=[int(e * L3) for e in vt])


def cert(name, d):
    L = lambda xs: '[' + ', '.join(str(e) for e in xs) + ']'
    LL = lambda M: '[' + ', '.join(L(r) for r in M) + ']'
    return ('def %s : Cert where\n  N := %s\n  Yt := %s\n  FL := %s\n  L1 := %d\n  XA := %s\n  L2 := %d\n  wn := %d\n  wd := %d\n  UT := %s\n  VT := %s\n'
            % (name, LL(d['N']), LL(d['Yt']), L(d['FL']), d['L1'], L(d['XA']), d['L2'], d['wn'], d['wd'], L(d['UT']), L(d['VT'])))


def main():
    out, names = [HEAD], []
    for i, arg in enumerate(sys.argv[1:]):
        net, X = arg.split(':')
        w = json.load(open('witness_%s.json' % net))[X]
        d = data(w)
        nm = 'w_%s_%s' % (net, X)
        names.append(nm)
        out.append('/-- %s + (%s + Z <-> %sZ). Species: %s -/' % (net, X, X, ' '.join(w['species'])))
        out.append(cert(nm, d))
        out.append('theorem %s_ok : check %s = true := by decide +kernel\n' % (nm, nm))
        if i == 0:                                   # forged certificates must be refused
            for tag, ch in (('w', dict(wn=d['wn'] + 1)), ('flux', dict(FL=[d['FL'][0] + 1] + d['FL'][1:])),
                            ('x', dict(XA=[d['XA'][0] + 1] + d['XA'][1:])), ('zero', dict(UT=[0] * len(d['UT']), VT=[0] * len(d['VT'])))):
                out.append(cert('%s_forged_%s' % (nm, tag), {**d, **ch}))
                out.append('theorem %s_forged_%s_refused : check %s_forged_%s = false := by decide +kernel\n' % (nm, tag, nm, tag))
    out.append('end QDecoy\n')
    out += ['#print axioms QDecoy.%s_ok' % nm for nm in names]
    print('\n'.join(out))


if __name__ == '__main__':
    main()
