"""Generate CexWitness.lean (untrusted generator; Lean's kernel checks). For each counterexample to D':
 (1) study `decoy-criterion`'s integer eigenpair check on the EXTENDED network (J u = -w v, J v = w u): +-iw are eigenvalues;
 (2) NEW: the CORE network (first n species, first nr reactions) at the same concentrations and fluxes:
 steady state; K = (positive scalar) * J_core computed from the same data; charpoly of K by the division-free
 Berkowitz algorithm; last 3 coefficients 0, the 7 others > 0, Hurwitz determinants H1..H6 > 0 (Laplace).
Usage: python3 gen_lean_cex.py file.json[:idx] ... > CexWitness.lean"""
import json, sys
from math import gcd
from fractions import Fraction as Fr
sys.path.insert(0, '../decoy-criterion')
import gen_lean
from berk import berkowitz

CORE = r'''
/-! ## Core stability (new in earlier study `stable-core-firing`)
`coreOk c n nr Lx` recomputes, from the same integer data, the core Jacobian scaled by the positive number
`L1 * Lx / L2` (an integer matrix `K`), its characteristic polynomial (Berkowitz, division-free), and checks: the
3 lowest coefficients are 0 (3 conservation laws), the other 7 are > 0, and the Hurwitz determinants H1..H6 of the
reduced degree-6 polynomial are > 0. Routh-Hurwitz (=> the 6 nonzero eigenvalues have negative real part) and
"eigenvalues of J restricted to the stoichiometric class = roots of the reduced polynomial" are NOT proved in Lean. -/
set_option maxRecDepth 100000
def matVec (M : List (List Int)) (v : List Int) : List Int := M.map (fun row => dotI row v)
def tpl (M : List (List Int)) (rho : List Int) : Nat → List Int → List Int → List Int
  | 0, _, acc => acc
  | k + 1, v, acc => tpl M rho k (matVec M v) (acc ++ [-(dotI rho v)])
def berkStep (A : List (List Int)) (p : List Int) (r : Nat) : List Int :=
  let M := (A.take (r - 1)).map (fun row => row.take (r - 1))
  let c := (A.take (r - 1)).map (fun row => row.getD (r - 1) 0)
  let rowr := A.getD (r - 1) []
  let T := tpl M (rowr.take (r - 1)) (r - 1) c [1, -(rowr.getD (r - 1) 0)]
  (List.range (r + 1)).map (fun i =>
    (List.range p.length).foldl (fun s j => if j ≤ i && i - j < T.length then s + T.getD (i - j) 0 * p.getD j 0 else s) 0)
def berk (A : List (List Int)) : List Int :=
  (List.range A.length).foldl (fun p r => berkStep A p (r + 1)) [1]
def dropCol (j : Nat) (row : List Int) : List Int := (row.take j) ++ (row.drop (j + 1))
def detF : Nat → List (List Int) → Int
  | 0, _ => 1
  | _ + 1, [] => 1
  | f + 1, row :: rows =>
    (List.range row.length).foldl (fun s j =>
      let a := row.getD j 0
      if a == 0 then s else
      let t := a * detF f (rows.map (dropCol j))
      if j % 2 == 0 then s + t else s - t) 0
def hurw (a : List Int) (k : Nat) : List (List Int) :=
  let n := a.length - 1
  (List.range k).map (fun (i : Nat) => (List.range k).map (fun (j : Nat) =>
    let idx : Int := 2 * ((j : Int) + 1) - ((i : Int) + 1)
    if 0 ≤ idx && idx ≤ (n : Int) then a.getD idx.toNat 0 else 0))
def coreK (c : Cert) (n nr Lx : Nat) : List (List Int) :=
  let N := (c.N.take n).map (fun row => row.take nr)
  let Yt := (c.Yt.take nr).map (fun y => y.take n)
  let FL := c.FL.take nr
  let sc : List Int := (c.XA.take n).map (fun a => (Lx : Int) / a)
  N.map (fun Ni => (List.range n).map (fun j =>
    dotI Ni (List.zipWith (fun f y => f * (Int.ofNat (y.getD j 0)) * sc.getD j 0) FL Yt)))
def coreOk (c : Cert) (n nr Lx : Nat) : Bool :=
  let N := (c.N.take n).map (fun row => row.take nr)
  let p := berk (coreK c n nr Lx)
  let pr := p.take (p.length - 3)
  Lx > 0 && (c.XA.take n).all (fun a => a > 0 && (Lx : Int) % a == 0)
    && (N.map (fun Ni => dotI Ni (c.FL.take nr))).all (fun a => a == 0)
    && p.length == n + 1 && (p.drop (p.length - 3)).all (fun a => a == 0)
    && pr.all (fun a => a > 0)
    && (List.range (pr.length - 1)).all (fun k => detF (k + 1) (hurw pr (k + 1)) > 0)
'''

def lcmL(xs):
    L = 1
    for e in xs: L = L * e // gcd(L, e)
    return L

def main():
    out = [gen_lean.HEAD.replace('namespace QDecoy', 'namespace QCex'), CORE]
    names = []
    for k, arg in enumerate(sys.argv[1:]):
        fn, _, idx = arg.partition(':')
        dat = json.load(open(fn))
        it = dat[int(idx or 0)] if isinstance(dat, list) else dat
        w = it['witness']
        d = gen_lean.data(w)
        n, nr = len(w['species']) - 2, len(w['reactions']) - 2
        Lx = lcmL(d['XA'][:n])
        # python mirror of the core check
        K = [[sum(d['N'][i][r] * d['FL'][r] * d['Yt'][r][j] * (Lx // d['XA'][j]) for r in range(nr)) for j in range(n)] for i in range(n)]
        p = berkowitz(K)
        assert p[-3:] == [0, 0, 0] and all(e > 0 for e in p[:-3]), p
        nm = 'c_%s_%s_%d' % (w['net'], w['X'], k)
        names.append(nm)
        out.append('/-- %s + (%s + Z <-> %sZ), omega = %s; species %s -/' % (w['net'], w['X'], w['X'], w['omega'], ' '.join(w['species'])))
        out.append(gen_lean.cert(nm, d))
        out.append('theorem %s_pair : check %s = true := by decide +kernel' % (nm, nm))
        out.append('theorem %s_core_stable : coreOk %s %d %d %d = true := by decide +kernel\n' % (nm, nm, n, nr, Lx))
        if k == 0:
            # forged: core with a perturbed flux on reaction 0 (steady state breaks), and Lx not a multiple
            out.append(gen_lean.cert(nm + '_forged_flux', {**d, 'FL': [d['FL'][0] + 1] + d['FL'][1:]}))
            out.append('theorem %s_forged_flux_refused : coreOk %s_forged_flux %d %d %d = false := by decide +kernel' % (nm, nm, n, nr, Lx))
            out.append('theorem %s_forged_Lx_refused : coreOk %s %d %d %d = false := by decide +kernel' % (nm, nm, n, nr, Lx + 1))
            # an UNSTABLE core state: reverse the sign convention by swapping net-change sign on one reaction pair -> must fail
            Nbad = [row[:] for row in d['N']]
            for row in Nbad: row[0], row[1] = row[1], row[0]
            out.append(gen_lean.cert(nm + '_forged_N', {**d, 'N': Nbad}))
            out.append('theorem %s_forged_N_refused : coreOk %s_forged_N %d %d %d = false := by decide +kernel\n' % (nm, nm, n, nr, Lx))
    # negative control: study `decoy-criterion`'s NINE + MpE witness sits at a SADDLE core state: coreOk must be false
    wq = json.load(open('../decoy-criterion/witness_NINE.json'))['MpE']
    dq = gen_lean.data(wq); Lq = lcmL(dq['XA'][:9])
    out.append(gen_lean.cert('laneQ_NINE_MpE_saddle', dq))
    out.append('theorem laneQ_NINE_MpE_pair : check laneQ_NINE_MpE_saddle = true := by decide +kernel')
    out.append('theorem laneQ_NINE_MpE_core_not_stable : coreOk laneQ_NINE_MpE_saddle 9 8 %d = false := by decide +kernel\n' % Lq)
    out.append('end QCex\n')
    out += ['#print axioms QCex.%s_pair\n#print axioms QCex.%s_core_stable' % (nm, nm) for nm in names]
    print('\n'.join(out))

if __name__ == '__main__':
    main()
