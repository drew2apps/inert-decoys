import NineRCert
import NineRCert.CharPoly
/-Not part of the library. Each `example` states that a checker
REFUSES a forged or wrong input (`= false`, kernel-evaluated). Run: `lake env lean Forge.lean` (no output = all hold). -/
set_option maxRecDepth 100000
namespace NineRCert

-- F1 sparse: c5 (which has negative coefficients) is refused by the positivity check
example : posOk c5 376 = false := by decide +kernel
-- F2 sparse: −Δ2 is refused
example : allPos (sub c3 (mul c1 c2)) = false := by decide +kernel
-- F3 sparse: X with its first term dropped fails the count check
example : posOk (X.drop 1) 4812 = false := by decide +kernel
-- F4 inputs: c1 is not of w-degree 2
example : inputOk 2 c1 = false := by decide +kernel
-- F5 inputs: an unsorted list is refused
example : wf c2.reverse = false := by decide +kernel
-- F6 Kronecker: the grouped encoding of c6 (negative coefficients) has a refused inner integer
example : (g3 c6).all (fun t => digitsNonneg0 t.2 KB3 slots3) = false := by decide +kernel
-- F7 Kronecker: c5 likewise
example : (g3 c5).all (fun t => digitsNonneg0 t.2 KB3 slots3) = false := by decide +kernel
-- F8 Kronecker: −Δ2 in two-level form is refused
example : (sub (g3 c3) (mul (g3 c1) (g3 c2))).all (fun t => digitsNonneg0 t.2 KB3 slots3) = false := by decide +kernel
-- F9 Kronecker: one unit removed from the lowest slot of Δ2's key-0 inner integer is refused (borrow)
example : digitsNonneg0 ((atK 0 (sub (mul (g3 c1) (g3 c2)) (g3 c3))) - 1) KB3 slots3 = false := by decide +kernel
-- F10 Kronecker: a coefficient −1 planted in a middle slot is refused
example : digitsNonneg0 ((atK 0 (sub (mul (g3 c1) (g3 c2)) (g3 c3))) - Int.ofNat (pow2 (KB3 * 1000))) KB3 slots3 = false := by decide +kernel
-- F11 hash: a wrong flint hash list (one value changed) is refused
example : ((sub (mul (g3 c1) (g3 c2)) (g3 c3)).map (fun t => (t.1, t.2.toNat % PR)) ==
    ((sub (mul (g3 c1) (g3 c2)) (g3 c3)).map (fun t => (t.1, t.2.toNat % PR + 1)))) = false := by decide +kernel
-- F12 field-wise order: key 1 (a^1) is not ≤ key 32 (b4^1) field by field, although 1 ≤ 32 as numbers
example : leFW 1 32 = false := by decide +kernel
-- F13 bound: the Δ3 L1 bound does not fit in 18 bits (so 21 is not vacuous)
example : Nat.blt d3Bound (2 ^ 18) = false := by decide +kernel
-- F14 charpoly: charCoeff 3 is not c4
example : (charCoeff 3 == c4) = false := by decide +kernel

end NineRCert
