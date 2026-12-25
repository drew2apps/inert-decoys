/-!
Lean core only: no Mathlib, no native_decide, no sorry.

# Simple imaginary pair, other roots stable, transversal: integer certificate for a decoy Hopf witness

Data as in study `decoy-criterion`'s `HopfWitness.lean`: stoichiometric matrix `N` (species × reactions), reactant exponents `Yt`
(reactions × species), positive fluxes `FL / L1` with `N · FL = 0`, positive concentrations `XA / L2`.
Then `J = (L2/L1) · A · diag(1/XA)` with the integer matrix `A = N · diag(FL) · Yt`, and
`det(λ I - J) = det(λ L1 diag(XA) - L2 A) / (L1^n Π XA)`. Write `Q(λ) := det(λ L1 diag(XA) - L2 A)`.

`check` verifies, in integer arithmetic:
1. the mass-action data (positivity, `N · FL = 0`);
2. `s · Q(t) = t^c (wd² t² + wn²) G(t)` for `t = 0..n` (`s > 0`; both sides have degree `≤ n`, so this is a
 polynomial identity): the spectrum of `J` is `0` (multiplicity `c`), `± i wn/wd`, and the roots of `G`;
3. `c` integer vectors `Zv` with `Zv · N = 0` and a nonzero `c × c` minor: the conservation laws account for the
 `c` zero eigenvalues (dimension of the left kernel of `N` is at least `c`);
4. all coefficients of `G` positive and all Hurwitz determinants of `G` positive: all roots of `G` have negative
 real part (Routh–Hurwitz); in particular `± i w` are simple roots of `Q`;
5. `R(t) = det` of the principal submatrix of `t L1 diag(XA) - L2 A` on the species `keep` (all species except the
 decoy target `X`, `Z`, `XZ`), for `t = 0..m`: `R` is, up to a positive factor, `r_X` (X clamped);
6. transversality: with `F = Q/λ` (up to a positive factor `F(λ) = (λ+β) p + α λ r_X`, Theorem Q1),
 `Re(iw r_X(iw) · conj F'(iw)) ≠ 0`, i.e. `Re dλ/dα ≠ 0` at `λ = iw`; the sign is recorded.
The implications in 2, 4 and 6 (polynomial identity from `n+1` values, Routh–Hurwitz, implicit function theorem,
and Theorem Q1 for `∂F/∂α = λ r_X`) are standard mathematics NOT proved in Lean.
-/
namespace HWit

def dotI (a b : List Int) : Int := (List.zipWith (· * ·) a b).foldl (· + ·) 0
def transpose (M : List (List Int)) (ncol : Nat) : List (List Int) :=
  (List.range ncol).map (fun j => M.map (fun r => r.getD j 0))

/-- fraction-free Gaussian elimination (Bareiss) with row swaps -/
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

/-- univariate integer polynomials, coefficient lists low → high -/
def pval (P : List Int) (t : Int) : Int := P.foldr (fun c acc => c + t * acc) 0
def padd (P Q : List Int) : List Int :=
  let n := max P.length Q.length
  (List.range n).map (fun i => P.getD i 0 + Q.getD i 0)
def pmul (P Q : List Int) : List Int :=
  P.zipIdx.foldl (fun acc (a, i) => padd acc (List.replicate i 0 ++ Q.map (a * ·))) []
def pderiv (P : List Int) : List Int := (P.zipIdx.map (fun (a, i) => a * (i : Int))).drop 1
/-- `(Re, Im)` of `wd^d · P(i wn / wd)`, `d = P.length - 1` -/
def atI (P : List Int) (wn wd : Int) : Int × Int :=
  let d := P.length - 1
  P.zipIdx.foldl (fun (acc : Int × Int) (a, k) =>
    let v := a * wn ^ k * wd ^ (d - k)
    match k % 4 with
    | 0 => (acc.1 + v, acc.2)
    | 1 => (acc.1, acc.2 + v)
    | 2 => (acc.1 - v, acc.2)
    | _ => (acc.1, acc.2 - v)) (0, 0)

/-- Hurwitz matrix of `G` (coefficients low → high, degree `d`), order `k` -/
def hurwitzMat (G : List Int) (k : Nat) : List (List Int) :=
  let d := G.length - 1
  let a := fun (j : Int) => if j < 0 || j > (d : Int) then (0 : Int) else G.getD (d - j.toNat) 0
  (List.range k).map (fun (i : Nat) => (List.range k).map (fun (j : Nat) => a (2 * ((j : Int) + 1) - ((i : Int) + 1))))

structure Cert where
  N : List (List Int)
  Yt : List (List Int)
  FL : List Int
  L1 : Int
  XA : List Int
  L2 : Int
  wn : Int
  wd : Int
  c : Nat
  s : Int
  G : List Int
  Zv : List (List Int)
  Zcols : List Nat
  keep : List Nat
  R : List Int

def Amat (c : Cert) : List (List Int) :=
  let n := c.XA.length
  c.N.map (fun Ni => (List.range n).map (fun j =>
    dotI Ni (List.zipWith (fun f y => f * y.getD j 0) c.FL c.Yt)))
def Mt (c : Cert) (A : List (List Int)) (t : Int) : List (List Int) :=
  A.zipIdx.map (fun (row, i) => row.zipIdx.map (fun (a, j) =>
    (if i == j then t * c.L1 * c.XA.getD i 0 else 0) - c.L2 * a))
def sub (M : List (List Int)) (S : List Nat) : List (List Int) :=
  S.map (fun i => S.map (fun j => (M.getD i []).getD j 0))

def Qpoly (c : Cert) : List Int :=
  pmul (List.replicate c.c 0 ++ [c.wn * c.wn, 0, c.wd * c.wd]) c.G

def transNum (c : Cert) : Int :=
  let F := (Qpoly c).drop 1
  let Fp := pderiv F
  let r := atI c.R c.wn c.wd
  let f := atI Fp c.wn c.wd
  -- iw · R(iw) ∝ (-wn · r.Im) + i (wn · r.Re)
  (-(c.wn * r.2)) * f.1 + (c.wn * r.1) * f.2

def check (c : Cert) : Bool :=
  let n := c.XA.length
  let A := Amat c
  let Q := Qpoly c
  -- 1. mass-action data
  c.FL.all (· > 0) && c.XA.all (· > 0) && c.L1 > 0 && c.L2 > 0 && c.wn > 0 && c.wd > 0 && c.s > 0
    && c.N.length == n && c.N.all (fun r => r.length == c.FL.length) && c.Yt.length == c.FL.length
    && c.Yt.all (fun y => y.length == n && y.all (· ≥ 0))
    && (c.N.map (fun Ni => dotI Ni c.FL)).all (· == 0)
  -- 2. s · Q(t) = t^c (wd² t² + wn²) G(t), t = 0..n, degree bound
    && decide (Q.length ≤ n + 1) && c.c ≥ 1
    && (List.range (n + 1)).all (fun t => c.s * detI (Mt c A t) == pval Q t)
  -- 3. conservation laws
    && c.Zv.length == c.c && c.Zcols.length == c.c
    && c.Zv.all (fun z => z.length == n && (transpose c.N c.FL.length).all (fun col => dotI z col == 0))
    && detI (c.Zv.map (fun z => c.Zcols.map (fun j => z.getD j 0))) != 0
  -- 4. G Hurwitz-stable
    && c.G.length ≥ 2 && c.G.all (· > 0)
    && (List.range (c.G.length - 1)).all (fun k => detI (hurwitzMat c.G (k + 1)) > 0)
  -- 5. R = det of the clamped principal submatrix, t = 0..m
    && decide (c.R.length ≤ c.keep.length + 1) && c.keep.all (· < n)
    && (List.range (c.keep.length + 1)).all (fun t => detI (sub (Mt c A t) c.keep) == pval c.R t)
  -- 6. transversality
    && transNum c != 0

end HWit
