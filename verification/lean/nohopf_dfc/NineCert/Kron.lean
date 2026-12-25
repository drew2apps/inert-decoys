import NineCert.SPoly
/-!
# Kronecker encoding of sparse polynomials as big integers (kernel GMP arithmetic)



`enc p` evaluates the sparse polynomial `p` at the point
 `b4 = 1`, and `v = 2 ^ (K * W v)` for the other nine variables,
with `K = 33` bits per slot and mixed-radix weights `W` (radix 11 for `b10`, radix 6 for the other eight variables,
`b4` dropped). Evaluation at a point is a ring homomorphism, so `enc (p * q) = enc p * enc q` etc. hold as facts of
mathematics; the checks below therefore evaluate the defining formulas of `Δ2 … T` *on the integers `enc c_k`*,
using only `Int` addition and multiplication (which the kernel performs with GMP).

`digitsNonneg N S` says: `0 < N < 2 ^ (K*S)` and every base-`2^K` digit of `N` is `< 2^(K-1)`. If `N = enc p` where
`p` is homogeneous (so `b4 = 1` loses nothing), has its monomials inside the radix box and all coefficients of
absolute value `< 2^(K-1)`, then this says that all coefficients of `p` are `≥ 0` and `p ≠ 0` (uniqueness of the
balanced base-`2^K` expansion). These side conditions are discharged in `REPORT.md` (degree and L1 bounds) and the
input-side parts of them (`inputsOk`) are checked by the kernel here.
-/
namespace NineCert

def K : Nat := 33

/-- exponent of variable `i` (0 = a, 1 = b4, 2 = b10, 3 = c, 4 = s, 5 = r, 6 = u3, 7 = v6, 8 = x9, 9 = y12) -/
def field (key i : Nat) : Nat := (key >>> (5 * i)) &&& 31

/-- radix of each variable in the box (b4 is dropped: radix irrelevant, weight 0) -/
def radix : List Nat := [6, 1, 11, 6, 6, 6, 6, 6, 6, 6]

/-- mixed-radix weights: a ↦ 1, b4 ↦ 0 (dropped), b10 ↦ 6, c ↦ 66, then ×6 each -/
def weights : List Nat := [1, 0, 6, 66, 396, 2376, 14256, 85536, 513216, 3079296]

/-- number of slots in the box = 6^8 * 11 -/
def slots : Nat := 18475776

/-- `2 ^ n`, split so that every kernel `Nat.pow` has exponent `< 2^24` (the kernel's GMP fast path) -/
def pow2 (n : Nat) : Nat := (2 ^ 1048576) ^ (n / 1048576) * 2 ^ (n % 1048576)

def idx (key : Nat) : Nat :=
  ((List.range 10).zip weights).foldl (fun (acc : Nat) (iw : Nat × Nat) => acc + field key iw.1 * iw.2) 0

def sumI : List Int → Int
  | [] => 0
  | x :: rest => x + sumI rest

def pairI : List Int → List Int
  | [] => []
  | [x] => [x]
  | x :: y :: rest => (x + y) :: pairI rest

def sumBal : Nat → List Int → Int
  | 0, l => sumI l
  | _ + 1, [] => 0
  | _ + 1, [x] => x
  | n + 1, l => sumBal n (pairI l)

/-- the encoding, as a plain sum: Σ coef · 2^(K · idx key) (specification; slow and memory-hungry in the kernel) -/
def encSpec (p : Poly) : Int :=
  sumBal 64 (p.map (fun t => t.2 * Int.ofNat (pow2 (K * idx t.1))))

/-- insert into a list sorted by first component, ascending -/
def insIdx (x : Nat × Int) : List (Nat × Int) → List (Nat × Int)
  | [] => [x]
  | y :: rest => match Nat.ble x.1 y.1 with
    | true => x :: y :: rest
    | false => y :: insIdx x rest

def sortIdx : List (Nat × Int) → List (Nat × Int)
  | [] => []
  | x :: rest => insIdx x (sortIdx rest)

def headIdx : List (Nat × Int) → Nat
  | [] => 0
  | x :: _ => x.1

/-- `encTree l = Σ c · 2^(K · (i − i₀))` for `l` sorted ascending by `i`, `i₀` its first index; balanced splitting
keeps every intermediate integer no longer than the index span of its sublist -/
def encTree : Nat → List (Nat × Int) → Int
  | _, [] => 0
  | _, [x] => x.2
  | 0, l => sumI (l.map (fun t => t.2 * Int.ofNat (pow2 (K * (t.1 - headIdx l)))))
  | n + 1, l =>
    let L := l.take (l.length / 2)
    let H := l.drop (l.length / 2)
    encTree n L + Int.ofNat (pow2 (K * (headIdx H - headIdx L))) * encTree n H

/-- the encoding used in the checks: `pow2 (K·i₀) · encTree (sorted terms)`; equal to `encSpec p` because after
sorting every index is `≥ i₀` (so the Nat subtractions are exact) and sorting does not change the sum -/
def encWith (ix : Nat → Nat) (p : Poly) : Int :=
  let l := sortIdx (p.map (fun t => (ix t.1, t.2)))
  Int.ofNat (pow2 (K * headIdx l)) * encTree 64 l

def enc (p : Poly) : Int := encWith idx p

/-! ## Slicing by the exponent of `y12`

To keep kernel memory low, a polynomial is also handled as the list of its `y12`-slices: slice `j` is the
polynomial (in the other eight variables, `b4` still dropped) multiplying `y12^j`, encoded with the weights below
(`y12` weight 0, box of `slots8 = 6^7 * 11` slots). Products of polynomials become convolutions of slice lists. -/

def weights8 : List Nat := [1, 0, 6, 66, 396, 2376, 14256, 85536, 513216, 0]

def slots8 : Nat := 3079296

def idx8 (key : Nat) : Nat :=
  ((List.range 10).zip weights8).foldl (fun (acc : Nat) (iw : Nat × Nat) => acc + field key iw.1 * iw.2) 0

def degY (p : Poly) : Nat := p.foldl (fun (m : Nat) t => max m (field t.1 9)) 0

/-- the `y12`-slices of `p`, encoded -/
def slices (p : Poly) : List Int :=
  (List.range (degY p + 1)).map (fun j => encWith idx8 (p.filter (fun t => Nat.beq (field t.1 9) j)))

def addS : List Int → List Int → List Int
  | [], q => q
  | p, [] => p
  | x :: p, y :: q => (x + y) :: addS p q

def negS (p : List Int) : List Int := p.map (fun x => -x)

def subS (p q : List Int) : List Int := addS p (negS q)

def smulS (c : Int) (p : List Int) : List Int := p.map (fun x => c * x)

/-- convolution; only products of existing slices are formed (no forced zero factors) -/
def mulS (p q : List Int) : List Int :=
  (List.range (p.length + q.length - 1)).map (fun k =>
    sumI (((List.range p.length).filter (fun i => Nat.ble i k && Nat.blt (k - i) q.length)).map
      (fun i => p.getD i 0 * q.getD (k - i) 0)))

/-- bit `K-1` of every one of the `S` digits -/
def highMask (S : Nat) : Nat := (pow2 (K * S) - 1) / (2 ^ K - 1) * 2 ^ (K - 1)

def digitsNonneg (N : Int) (S : Nat) : Bool :=
  match N with
  | Int.ofNat n => Nat.blt 0 n && Nat.blt n (pow2 (K * S)) && Nat.beq (n &&& highMask S) 0
  | Int.negSucc _ => false

/-- like `digitsNonneg` but also accepts `0` (an empty slice) -/
def digitsNonneg0 (N : Int) (S : Nat) : Bool :=
  match N with
  | Int.ofNat n => Nat.blt n (pow2 (K * S)) && Nat.beq (n &&& highMask S) 0
  | Int.negSucc _ => false

/-- w-degree: total exponent in the eight variables other than s, r -/
def wdeg (key : Nat) : Nat :=
  field key 0 + field key 1 + field key 2 + field key 3 + field key 6 + field key 7 + field key 8 + field key 9

/-- input side conditions for a coefficient polynomial of w-degree `d`: canonical, homogeneous of w-degree `d`,
exponent of every variable ≤ 1 except b4, b10 ≤ 2 -/
def inputOk (d : Nat) (p : Poly) : Bool :=
  wf p && p.all (fun t =>
    Nat.beq (wdeg t.1) d &&
    (List.range 10).all (fun i => Nat.ble (field t.1 i) (if i == 1 || i == 2 then 2 else 1)))

/-- L1 norm (sum of absolute values of coefficients) -/
def l1 (p : Poly) : Nat := p.foldl (fun (acc : Nat) t => acc + t.2.natAbs) 0

end NineCert
