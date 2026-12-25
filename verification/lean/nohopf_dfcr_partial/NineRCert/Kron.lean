import NineRCert.SPoly
/-!
# Two-level Kronecker encoding for NINE_R (kernel GMP arithmetic)

Kron`), unreviewed.

A sparse polynomial in the 14 chart variables is split as a formal sum over *outer* keys (the exponents of the outer
variables, kept in their key fields) of *inner* integers: the inner part (the other variables) evaluated at `b4 = 1`
and `v = 2 ^ (KB * W v)` with mixed-radix weights `W`. Evaluation at a point is a ring homomorphism, so products
of polynomials become sums over pairs of outer keys of products of inner integers (`tmul`, `mulAt`), computed by
the kernel with GMP. Outer keys add field by field (no carry while every outer exponent stays `< 16`).

`digitsNonneg0 N KB S`: `0 ≤ N < 2^(KB·S)` and every base-`2^KB` digit of `N` is `< 2^(KB−1)`. If `N` is the inner
integer of a slice that is homogeneous in the w-grading (so `b4 = 1` loses nothing), with monomials in the radix box
and every coefficient of absolute value `< 2^(KB−1)`, this says that all coefficients of the slice are `≥ 0`
(uniqueness of the balanced expansion). Side conditions: see `REPORT.md`.
-/
namespace NineRCert

def field (key i : Nat) : Nat := (key >>> (5 * i)) &&& 31

/-- `2 ^ n`, every kernel `Nat.pow` with exponent `< 2^24` (GMP fast path) -/
def pow2 (n : Nat) : Nat := (2 ^ 1048576) ^ (n / 1048576) * 2 ^ (n % 1048576)

def idxW (w : List Nat) (key : Nat) : Nat :=
  ((List.range 14).zip w).foldl (fun (acc : Nat) (iw : Nat × Nat) => acc + field key iw.1 * iw.2) 0

def sumI : List Int → Int
  | [] => 0
  | x :: rest => x + sumI rest

/-- formal sums: (outer key, inner integer); repeated keys allowed -/
abbrev TL := List (Nat × Int)

def insertAdd (k : Nat) (x : Int) : TL → TL
  | [] => [(k, x)]
  | (k', y) :: rest => match Nat.beq k' k with
    | true => (k, y + x) :: rest
    | false => (k', y) :: insertAdd k x rest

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

/-- `encTree kb l = Σ c · 2^(kb · (i − i₀))` for `l` sorted ascending by `i` (earlier study `stable-core-firing`'s balanced encoder) -/
def encTree (kb : Nat) : Nat → List (Nat × Int) → Int
  | _, [] => 0
  | _, [x] => x.2
  | 0, l => sumI (l.map (fun t => t.2 * Int.ofNat (pow2 (kb * (t.1 - headIdx l)))))
  | n + 1, l =>
    let L := l.take (l.length / 2)
    let H := l.drop (l.length / 2)
    encTree kb n L + Int.ofNat (pow2 (kb * (headIdx H - headIdx L))) * encTree kb n H

/-- `Σ c · 2^(kb · i)` over the (index, coefficient) list `l` -/
def encL (kb : Nat) (l : List (Nat × Int)) : Int :=
  let s := sortIdx l
  Int.ofNat (pow2 (kb * headIdx s)) * encTree kb 64 s

def insertG (k : Nat) (x : Nat × Int) : List (Nat × List (Nat × Int)) → List (Nat × List (Nat × Int))
  | [] => [(k, [x])]
  | (k', l) :: rest => match Nat.beq k' k with
    | true => (k, x :: l) :: rest
    | false => (k', l) :: insertG k x rest

/-- split `p` by outer key (`key &&& vmask`) and encode each inner part with bit width `kb` and weights `w`;
every term of `p` goes to exactly one group, so the formal sum equals `p` -/
def group (kb vmask : Nat) (w : List Nat) (p : Poly) : TL :=
  (p.foldl (fun acc t => insertG (t.1 &&& vmask) (idxW w t.1, t.2) acc) []).map (fun g => (g.1, encL kb g.2))

def tmul (p q : TL) : TL := p.flatMap (fun a => q.map (fun b => (a.1 + b.1, a.2 * b.2)))

def tneg (p : TL) : TL := p.map (fun t => (t.1, -t.2))

def tsmul (c : Int) (p : TL) : TL := p.map (fun t => (t.1, c * t.2))

/-- the inner integer at outer key `k` (sum over all entries with that key) -/
def atK (k : Nat) (p : TL) : Int := sumI (p.map (fun t => if Nat.beq t.1 k then t.2 else 0))

/-- `t ≤ k` field by field (exponent fields `< 16`): no borrow sets bit 4 of a field -/
def leFW (t k : Nat) : Bool := Nat.ble t k && Nat.beq ((k - t) &&& highBits) 0

/-- the inner integer of the product `p · q` at outer key `k` -/
def mulAt (k : Nat) (p q : TL) : Int :=
  sumI (p.map (fun a => if leFW a.1 k then a.2 * atK (k - a.1) q else 0))

/-- bit `kb−1` of every one of the `S` digits of width `kb` -/
def highMask (kb S : Nat) : Nat := (pow2 (kb * S) - 1) / (2 ^ kb - 1) * 2 ^ (kb - 1)

def digitsNonneg0 (N : Int) (kb S : Nat) : Bool :=
  match N with
  | Int.ofNat n => Nat.blt n (pow2 (kb * S)) && Nat.beq (n &&& highMask kb S) 0
  | Int.negSucc _ => false

def PR : Nat := 2 ^ 61 - 1

/-- L1 norm -/
def l1 (p : Poly) : Nat := p.foldl (fun (acc : Nat) t => acc + t.2.natAbs) 0

/-- insertion sort by key, strictly decreasing (keys of a grouped list are distinct) -/
def insDesc (x : Nat × Int) : TL → TL
  | [] => [x]
  | y :: rest => match Nat.blt y.1 x.1 with
    | true => x :: y :: rest
    | false => y :: insDesc x rest

def sortDesc : TL → TL
  | [] => []
  | x :: rest => insDesc x (sortDesc rest)

/-- grouped and sorted by outer key, so that `SPoly`'s `add`, `sub`, `mul` (sorted merge on keys, coefficients now
big inner integers) compute canonical two-level forms -/
def groupS (kb vmask : Nat) (w : List Nat) (p : Poly) : TL := sortDesc (group kb vmask w p)

end NineRCert
