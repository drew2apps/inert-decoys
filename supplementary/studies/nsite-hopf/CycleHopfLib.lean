/-!
Lean core only: no Mathlib, no native_decide, no sorry.

# Endpoints of an exact Hopf bracket for an n-site phosphorylation cycle

Data at one parameter value: stoichiometric matrix `N` (species × reactions), reactant exponents `Yt`
(reactions × species), positive integer fluxes `FL` (scale `L1`) with `N · FL = 0`, positive integer concentrations
`XA` (scale `L2`). Then `XA/L2` is a positive steady state of mass action with the positive rate constants
`k_r = (FL_r/L1) / (XA/L2)^{y_r}`, and its Jacobian is `J = (L2/L1) A diag(1/XA)`, `A = N diag(FL) Yt`, so
`det(t I - J) = det(t L1 diag(XA) - L2 A) / (L1^m Π XA)`.

`checkEnd e σ` verifies in integer arithmetic:
1. positivity of the data and `N · FL = 0`;
2. `s · det(t L1 diag(XA) - L2 A) = t^c P(t)` for `t = 0..m` (`s > 0`, `deg ≤ m`): a polynomial identity, so the
   characteristic polynomial is `t^c P(t)` up to a positive factor;
3. `c` integer vectors `Zv` with `Zv · N = 0` and a nonzero `c × c` minor (the `c` zeros are conservation laws);
4. all coefficients of `P` positive, Hurwitz determinants `H_1 .. H_{d-2}` of `P` positive, and `σ · H_{d-1} > 0`.
`sameFamily lo hi j` checks that the two endpoints share `N`, `Yt`, `FL`, `L1`, `c` and the concentrations of every
species except `j`, and that species `j` has the larger concentration at `lo`.
The implications in 2 (identity from `m+1` values) and the use of Liu's Hopf criterion are standard mathematics not
proved in Lean.
-/
namespace CHopf

def dotI (a b : List Int) : Int := (List.zipWith (· * ·) a b).foldl (· + ·) 0
def transpose (M : List (List Int)) (ncol : Nat) : List (List Int) :=
  (List.range ncol).map (fun j => M.map (fun r => r.getD j 0))

def bareiss : Nat → List (List Int) → Int → Int
  | 0, _, _ => 1
  | fuel + 1, M, prev =>
    match M with
    | [] => 1
    | _ =>
      match M.findIdx? (fun r => r.headD 0 != 0) with
      | none => 0
      | some i =>
        let piv := M.getD i []
        let rest := M.eraseIdx i
        let sgn : Int := if i % 2 == 0 then 1 else -1
        let p := piv.headD 0
        match rest with
        | [] => sgn * p
        | _ =>
          let M' := rest.map (fun r =>
            List.zipWith (fun a b => (p * b - r.headD 0 * a) / prev) piv.tail r.tail)
          sgn * bareiss fuel M' p

def detI (M : List (List Int)) : Int := bareiss (M.length + 1) M 1
def pval (P : List Int) (t : Int) : Int := P.foldr (fun c acc => c + t * acc) 0

def hurwitzMat (G : List Int) (k : Nat) : List (List Int) :=
  let d := G.length - 1
  let a := fun (j : Int) => if j < 0 || j > (d : Int) then (0 : Int) else G.getD (d - j.toNat) 0
  (List.range k).map (fun (i : Nat) => (List.range k).map (fun (j : Nat) => a (2 * ((j : Int) + 1) - ((i : Int) + 1))))

structure Endpoint where
  N : List (List Int)
  Yt : List (List Int)
  FL : List Int
  L1 : Int
  XA : List Int
  L2 : Int
  c : Nat
  s : Int
  P : List Int
  Zv : List (List Int)
  Zcols : List Nat

def Amat (e : Endpoint) : List (List Int) :=
  let n := e.XA.length
  e.N.map (fun Ni => (List.range n).map (fun j =>
    dotI Ni (List.zipWith (fun f y => f * y.getD j 0) e.FL e.Yt)))
def Mt (e : Endpoint) (A : List (List Int)) (t : Int) : List (List Int) :=
  A.zipIdx.map (fun (row, i) => row.zipIdx.map (fun (a, j) =>
    (if i == j then t * e.L1 * e.XA.getD i 0 else 0) - e.L2 * a))

def checkEnd (e : Endpoint) (σ : Int) : Bool :=
  let n := e.XA.length
  let A := Amat e
  let Q := List.replicate e.c 0 ++ e.P
  let d := e.P.length - 1
  e.FL.all (· > 0) && e.XA.all (· > 0) && e.L1 > 0 && e.L2 > 0 && e.s > 0
    && e.N.length == n && e.N.all (fun r => r.length == e.FL.length) && e.Yt.length == e.FL.length
    && e.Yt.all (fun y => y.length == n && y.all (· ≥ 0))
    && (e.N.map (fun Ni => dotI Ni e.FL)).all (· == 0)
    && decide (Q.length ≤ n + 1) && e.c ≥ 1
    && (List.range (n + 1)).all (fun t => e.s * detI (Mt e A t) == pval Q t)
    && e.Zv.length == e.c && e.Zcols.length == e.c
    && e.Zv.all (fun z => z.length == n && (transpose e.N e.FL.length).all (fun col => dotI z col == 0))
    && detI (e.Zv.map (fun z => e.Zcols.map (fun j => z.getD j 0))) != 0
    && d ≥ 3 && e.P.all (· > 0)
    && (List.range (d - 2)).all (fun k => detI (hurwitzMat e.P (k + 1)) > 0)
    && σ * detI (hurwitzMat e.P (d - 1)) > 0

def sameFamily (lo hi : Endpoint) (j : Nat) : Bool :=
  lo.N == hi.N && lo.Yt == hi.Yt && lo.FL == hi.FL && lo.L1 == hi.L1 && lo.c == hi.c
    && lo.XA.length == hi.XA.length && j < lo.XA.length
    && (List.range lo.XA.length).all (fun i =>
         if i == j then lo.XA.getD i 0 * hi.L2 > hi.XA.getD i 0 * lo.L2
         else lo.XA.getD i 0 * hi.L2 == hi.XA.getD i 0 * lo.L2)

end CHopf
