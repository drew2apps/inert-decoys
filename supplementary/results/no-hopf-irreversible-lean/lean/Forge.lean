import NineCert
/-Not part of the library. Each `example` states that a checker
REFUSES a forged or wrong input (`= false`, kernel-evaluated). Run: `lake env lean Forge.lean` (no output = all hold). -/
set_option maxRecDepth 100000
namespace NineCert

-- F1 sparse: −Δ2 is refused by the positivity check
example : allPos (sub c3 (mul c1 c2)) = false := by decide +kernel
-- F2 sparse: c5 (which has negative coefficients) is refused
example : allPos c5 = false := by decide +kernel
-- F3 sparse: a dropped term changes the count check for X
example : (wf (X.drop 1) && allPos (X.drop 1) && (X.drop 1).length == 420) = false := by decide +kernel
-- F4 Kronecker: c6 (7 negative coefficients) has a refused slice
example : (slices c6).all (fun x => digitsNonneg0 x slots8) = false := by decide +kernel
-- F5 Kronecker: c5 likewise
example : (slices c5).all (fun x => digitsNonneg0 x slots8) = false := by decide +kernel
-- F6 Kronecker: −(slice 1 of Δ3) is refused
example : digitsNonneg0 (-(sD3.getD 1 0)) slots8 = false := by decide +kernel
-- F7 Kronecker: one unit removed from the lowest slot of a Δ3 slice is refused (borrow sets a high bit)
example : digitsNonneg0 (sD3.getD 0 0 - 1) slots8 = false := by decide +kernel
-- F8 Kronecker: a coefficient −1 planted in a middle slot of a Δ3 slice is refused
example : digitsNonneg0 (sD3.getD 2 0 - Int.ofNat (pow2 (K * 1000))) slots8 = false := by decide +kernel
-- F9 hash: a wrong flint hash is refused
example : sliceOk (sD3.getD 0 0) (hashD3.getD 0 0 + 1) = false := by decide +kernel
-- F10 hash: slices swapped are refused
example : sliceOk (sD3.getD 0 0) (hashD3.getD 1 0) = false := by decide +kernel
-- F11 inputs: c1 is not of w-degree 2
example : inputOk 2 c1 = false := by decide +kernel
-- F12 inputs: an unsorted list is refused
example : wf c2.reverse = false := by decide +kernel
-- F13 bound: the L1 bound does not fit in 30 bits (so K = 33 is not slack-free)
example : Nat.blt tBound (2 ^ 30) = false := by decide +kernel

end NineCert
