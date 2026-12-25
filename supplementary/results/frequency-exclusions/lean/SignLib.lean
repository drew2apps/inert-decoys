/-!
Lean core only: no Mathlib, no native_decide, no sorry.

# Coefficients of the characteristic polynomial of a mass-action Jacobian, by Cauchy–Binet

Convex parameters: `J = N · diag(v) · Yᵀ · diag(h)`, with `N` the stoichiometric matrix, `Y` the reactant
(complex) matrix, `v_r` the reaction fluxes (here: polynomials in cycle fluxes `f, r1..r4`) and `h_s = 1/x_s`.
For the coefficient `a_k` of `λ^(n-k)` in `det(λ I - J)` we use
 `a_k = (-1)^k Σ_{|S|=k} Σ_{|R|=k} det N[S,R] · det Y[S,R] · Π_{r∈R} v_r · Π_{s∈S} h_s`
(principal-minor expansion of the characteristic polynomial + Cauchy–Binet; standard linear algebra,
NOT proved in Lean). The kernel computes the right-hand side exactly from the reaction list.
Polynomials are lists of (exponent vector, integer coefficient), kept sorted and merged.
-/
namespace HSign

abbrev Mono := List Nat
abbrev Poly := List (Mono × Int)

def monoLt : Mono → Mono → Bool
  | [], [] => false
  | [], _ :: _ => true
  | _ :: _, [] => false
  | a :: as, b :: bs => if a < b then true else if a == b then monoLt as bs else false

/-- insert one term into a sorted (strictly increasing) polynomial, merging and dropping zeros -/
def ins (t : Mono × Int) : Poly → Poly
  | [] => if t.2 == 0 then [] else [t]
  | u :: us =>
    if monoLt t.1 u.1 then (if t.2 == 0 then u :: us else t :: u :: us)
    else if t.1 == u.1 then (if t.2 + u.2 == 0 then us else (u.1, t.2 + u.2) :: us)
    else u :: ins t us

def add (p q : Poly) : Poly := q.foldl (fun acc t => ins t acc) p
def scale (c : Int) (p : Poly) : Poly := if c == 0 then [] else p.map (fun t => (t.1, c * t.2))
def neg (p : Poly) : Poly := scale (-1) p
def sub (p q : Poly) : Poly := add p (neg q)
def mmul (a b : Mono) : Mono := List.zipWith (· + ·) a b
def mul (p q : Poly) : Poly :=
  p.foldl (fun acc t => q.foldl (fun acc2 u => ins (mmul t.1 u.1, t.2 * u.2) acc2) acc) []
/-- set variable `i` to zero -/
def at0 (i : Nat) (p : Poly) : Poly := p.filter (fun t => t.1.getD i 0 == 0)
/-- partial derivative in variable `i` (term by term; distinct monomials stay distinct and in order) -/
def dvar (i : Nat) (p : Poly) : Poly :=
  (p.filter (fun t => t.1.getD i 0 != 0)).map
    (fun t => (t.1.set i (t.1.getD i 0 - 1), t.2 * (t.1.getD i 0 : Int)))
def allPos (p : Poly) : Bool := !p.isEmpty && p.all (fun t => t.2 > 0)
def allNonneg (p : Poly) : Bool := p.all (fun t => t.2 ≥ 0)
def var (nv i : Nat) : Poly := [((List.replicate nv 0).set i 1, 1)]
def one (nv : Nat) : Poly := [(List.replicate nv 0, 1)]

/-- determinant of a small integer matrix by Laplace expansion along the first row (zero entries skipped) -/
def det : Nat → List (List Int) → Int
  | 0, _ => 1
  | fuel + 1, M =>
    match M with
    | [] => 1
    | row :: rest =>
      (row.zipIdx).foldl (fun acc (a, j) =>
        if a == 0 then acc
        else acc + (if j % 2 == 0 then 1 else -1) * a * det fuel (rest.map (fun r => r.eraseIdx j))) 0

/-- all `k`-subsets of `[0, n)` as increasing lists -/
def subsets : Nat → Nat → List (List Nat)
  | _, 0 => [[]]
  | 0, _ + 1 => []
  | n + 1, k + 1 => subsets n (k + 1) ++ (subsets n k).map (fun s => s ++ [n])

structure Net where
  nsp : Nat                     -- species
  nv : Nat                      -- variables (flux variables first, then h_s for each species)
  hoff : Nat                    -- index of h_0
  rx : List (List Nat × List Nat)   -- reactions: reactant species (with multiplicity), product species
  flux : List Poly              -- flux polynomial of each reaction

def count (l : List Nat) (s : Nat) : Int := (l.filter (· == s)).length
def Nmat (G : Net) : List (List Int) :=
  (List.range G.nsp).map (fun s => G.rx.map (fun r => count r.2 s - count r.1 s))
def Ymat (G : Net) : List (List Int) :=
  (List.range G.nsp).map (fun s => G.rx.map (fun r => count r.1 s))
def sub2 (M : List (List Int)) (S R : List Nat) : List (List Int) :=
  S.map (fun s => R.map (fun r => (M.getD s []).getD r 0))
def hmono (G : Net) (S : List Nat) : Mono :=
  (List.range G.nv).map (fun i => if i ≥ G.hoff && S.contains (i - G.hoff) then 1 else 0)

/-- one Cauchy–Binet term block: all reaction subsets `R` for one species subset `S` -/
def termsFor (N Y : List (List Int)) (flux : List Poly) (nv hoff k : Nat) (sgn : Int)
    (RR : List (List Nat)) (S : List Nat) (acc : Poly) : Poly :=
  RR.foldl (fun acc2 R =>
      let dy := det k (sub2 Y S R)
      if dy == 0 then acc2 else
      let dn := det k (sub2 N S R)
      if dn == 0 then acc2 else
      add acc2 (R.foldl (fun p r => mul p (flux.getD r []))
        [((List.range nv).map (fun i => if i ≥ hoff && S.contains (i - hoff) then 1 else 0), sgn * dn * dy)])) acc

/-- `a_k` by Cauchy–Binet, with the matrices and the subset lists passed as (literal) arguments -/
def coeffM (N Y : List (List Int)) (flux : List Poly) (nv hoff k : Nat) (SS RR : List (List Nat)) : Poly :=
  SS.foldl (fun acc S => termsFor N Y flux nv hoff k (if k % 2 == 0 then 1 else -1) RR S acc) []

/-- `a_k` by Cauchy–Binet from the reaction list -/
def coeffA (G : Net) (k : Nat) : Poly :=
  coeffM (Nmat G) (Ymat G) G.flux G.nv G.hoff k (subsets G.nsp k) (subsets G.rx.length k)


/-! ## Fast variant: sparse columns and bit-mask row sets -/

/-- column `r` of a matrix as a sparse list (row, entry), from a reaction list -/
def colN (G : Net) : List (List (Nat × Int)) :=
  G.rx.map (fun r => ((List.range G.nsp).map (fun s => (s, count r.2 s - count r.1 s))).filter (fun e => e.2 != 0))
def colY (G : Net) : List (List (Nat × Int)) :=
  G.rx.map (fun r => ((List.range G.nsp).map (fun s => (s, count r.1 s))).filter (fun e => e.2 != 0))

/-- number of set bits of `S` strictly below bit `s` -/
def below (S s : Nat) : Nat := (List.range s).foldl (fun c i => if S.testBit i then c + 1 else c) 0

/-- `det M[S, cols]` (rows = set bits of `S` in increasing order, columns in the given order) by Laplace
 expansion along the first column. Requires `popcount S = cols.length` (checked by the caller). -/
def detC : List (List (Nat × Int)) → Nat → Int
  | [], _ => 1
  | c :: cs, S =>
    c.foldl (fun acc (e : Nat × Int) =>
      if S.testBit e.1 then
        acc + (if below S e.1 % 2 == 0 then 1 else -1) * e.2 * detC cs (S - 2 ^ e.1)
      else acc) 0

def popc (S : Nat) : Nat := below S 16

/-- `a_k` by Cauchy–Binet: `SS` = row masks with `k` bits, `RR` = column subsets of size `k` -/
def coeffB (CN CY : List (List (Nat × Int))) (flux : List Poly) (nv hoff k : Nat)
    (SS : List Nat) (RR : List (List Nat)) : Poly :=
  let sgn : Int := if k % 2 == 0 then 1 else -1
  SS.foldl (fun acc S =>
    if popc S != k then acc else
    RR.foldl (fun acc2 R =>
      let dy := detC (R.map (fun r => CY.getD r [])) S
      if dy == 0 then acc2 else
      let dn := detC (R.map (fun r => CN.getD r [])) S
      if dn == 0 then acc2 else
      add acc2 (R.foldl (fun p r => mul p (flux.getD r []))
        [((List.range nv).map (fun i => if i ≥ hoff && S.testBit (i - hoff) then 1 else 0), sgn * dn * dy)])) acc) []

/-- all `k`-subsets of `[0, n)` as bit masks -/
def masks (n k : Nat) : List Nat := (subsets n k).map (fun s => s.foldl (fun m i => m + 2 ^ i) 0)

/-- `a_k` from the reaction list (fast form) -/
def coeffF (G : Net) (k : Nat) : Poly :=
  coeffB (colN G) (colY G) G.flux G.nv G.hoff k (masks G.nsp k) (subsets G.rx.length k)

/-! ## Polynomial identities through one big integer (Kronecker substitution)

`enc bits W p = Σ c · 2^(bits · Σ_j m_j W_j)` is evaluation at `x_j = 2^(bits·W_j)`, a ring homomorphism
`ℤ[x] → ℤ`. With mixed radix `W_j = Π_{i<j} rad_i`, a polynomial whose exponent in `x_j` is `< rad_j` for every `j`
and whose coefficients satisfy `2|c| < 2^bits` is recovered from `enc` (balanced base-`2^bits` digits). So for a
signed sum of products `Σ_t s_t Π_i f_{t,i}`, `idOK` checks (1) every product stays in the box (sum of per-variable
degrees `< rad_j`), (2) `2 Σ_t |s_t| Π_i ‖f_{t,i}‖₁ < 2^bits`, (3) `Σ_t s_t Π_i enc f_{t,i} = 0`; then the polynomial
identity `Σ_t s_t Π_i f_{t,i} = 0` holds. (This implication is the elementary argument just given; NOT proved in Lean.) -/

def weights (rad : List Nat) : List Nat :=
  (rad.foldl (fun (acc : List Nat × Nat) r => (acc.1 ++ [acc.2], acc.2 * r)) ([], 1)).1
def posn (W : List Nat) (m : Mono) : Nat := (List.zipWith (· * ·) W m).foldl (· + ·) 0
def enc (bits : Nat) (W : List Nat) (p : Poly) : Int :=
  p.foldl (fun acc t => acc + t.2 * Int.ofNat (2 ^ (bits * posn W t.1))) 0
def l1 (p : Poly) : Nat := p.foldl (fun a t => a + t.2.natAbs) 0
def maxdeg (p : Poly) (j : Nat) : Nat := p.foldl (fun a t => max a (t.1.getD j 0)) 0

def idOK (rad : List Nat) (bits : Nat) (ts : List (Int × List Poly)) : Bool :=
  let W := weights rad
  ts.all (fun t => t.2.all (fun f => f.all (fun u => u.1.length == rad.length)))
  && ts.all (fun t => (List.range rad.length).all
        (fun j => decide ((t.2.foldl (fun a f => a + maxdeg f j) 0) < rad.getD j 0)))
  && decide (2 * (ts.foldl (fun a t => a + t.1.natAbs * t.2.foldl (fun b f => b * l1 f) 1) 0) < 2 ^ bits)
  && (ts.foldl (fun a t => a + t.1 * t.2.foldl (fun b f => b * enc bits W f) 1) 0) == 0

end HSign
