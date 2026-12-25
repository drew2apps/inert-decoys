/-!
# Sparse integer polynomials for kernel evaluation (Lean core only, no Mathlib)



A polynomial is a `List (Nat × Int)`: each entry is (packed monomial key, coefficient). Up to 14 variables; the
exponent of variable `i` sits in bits `5i .. 5i+4` of the key. Canonical form (`wf`): keys strictly decreasing,
no zero coefficient, every exponent field `< 16` (bit 4 of each field clear). On canonical inputs whose exponent
fields are `< 16`, adding two keys adds the exponent vectors field by field with no carry (each sum `< 32`), so
`scale`/`mul` implement multiplication of monomials; `add` is the usual sorted merge.

What the kernel checks with these functions is the *computation*; that `add`, `mul` implement polynomial
addition and multiplication on canonical inputs is the (standard) correctness of a merge and of term-by-term
multiplication, argued in `REPORT.md`, not proved in Lean here.
-/
namespace NineRCert

abbrev Poly := List (Nat × Int)

def isZeroI : Int → Bool
  | Int.ofNat 0 => true
  | _ => false

def posI : Int → Bool
  | Int.ofNat (_ + 1) => true
  | _ => false

/-- merge-add with fuel (fuel `≥ length p + length q` suffices) -/
def addF : Nat → Poly → Poly → Poly
  | 0, p, q => p ++ q
  | _ + 1, [], q => q
  | _ + 1, p, [] => p
  | n + 1, (a, x) :: p, (b, y) :: q =>
    match Nat.blt b a with
    | true => (a, x) :: addF n p ((b, y) :: q)
    | false =>
      match Nat.blt a b with
      | true => (b, y) :: addF n ((a, x) :: p) q
      | false =>
        let z := x + y
        match isZeroI z with
        | true => addF n p q
        | false => (a, z) :: addF n p q

def add (p q : Poly) : Poly := addF (p.length + q.length + 1) p q

def scale (k : Nat) (c : Int) : Poly → Poly
  | [] => []
  | (a, x) :: p => (a + k, c * x) :: scale k c p

def neg (p : Poly) : Poly := scale 0 (-1) p

def sub (p q : Poly) : Poly := add p (neg q)

def pairSum : List Poly → List Poly
  | [] => []
  | [p] => [p]
  | p :: q :: rest => add p q :: pairSum rest

def sumList : List Poly → Poly
  | [] => []
  | p :: rest => add p (sumList rest)

/-- balanced summation; 64 rounds handle up to 2^64 summands -/
def sumAll : Nat → List Poly → Poly
  | 0, l => sumList l
  | _ + 1, [] => []
  | _ + 1, [p] => p
  | n + 1, l => sumAll n (pairSum l)

/-- product: one scaled copy of the longer factor per term of the shorter one, summed pairwise -/
def mul (p q : Poly) : Poly :=
  match Nat.ble p.length q.length with
  | true => sumAll 64 (p.map (fun t => scale t.1 t.2 q))
  | false => sumAll 64 (q.map (fun t => scale t.1 t.2 p))

def const (c : Int) : Poly := if c = 0 then [] else [(0, c)]

/-- bit 4 of each of the 14 five-bit fields -/
def highBits : Nat := 0x210842108421084210

def fieldsOk (k : Nat) : Bool := Nat.beq (k &&& highBits) 0 && Nat.blt k (2^70)

def sortedF : Poly → Bool
  | [] => true
  | [_] => true
  | (a, _) :: (b, y) :: rest => Nat.blt b a && sortedF ((b, y) :: rest)

/-- canonical form: strictly decreasing keys, nonzero coefficients, exponent fields < 16 -/
def wf (p : Poly) : Bool := sortedF p && p.all (fun t => !isZeroI t.2 && fieldsOk t.1)

def allPos (p : Poly) : Bool := p.all (fun t => posI t.2)

end NineRCert
