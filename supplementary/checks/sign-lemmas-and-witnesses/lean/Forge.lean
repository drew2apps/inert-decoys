import NineSigns
import NineRSigns
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
open HSign

/-! Forged certificates: each must evaluate to `false`. Not part of the library. -/
def PME_forged : Poly := [([3, 0, 1, 1, 2, 0, 0, 0, 1, 1], 3),
  ([3, 0, 1, 1, 2, 1, 0, 0, 1, 0], 1),
  ([3, 1, 0, 1, 1, 0, 0, 1, 1, 1], 1),
  ([3, 1, 0, 1, 1, 1, 0, 1, 0, 1], 1),
  ([3, 1, 0, 1, 1, 1, 0, 1, 1, 0], 1),
  ([3, 1, 0, 1, 2, 0, 0, 0, 1, 1], 1),
  ([3, 1, 0, 1, 2, 1, 0, 0, 1, 0], 1),
  ([3, 1, 1, 0, 1, 0, 0, 1, 1, 1], 2),
  ([3, 1, 1, 0, 1, 1, 0, 1, 0, 1], 2),
  ([3, 1, 1, 0, 1, 1, 0, 1, 1, 0], 2),
  ([3, 1, 1, 0, 2, 1, 0, 0, 1, 0], 1),
  ([3, 1, 1, 1, 1, 0, 0, 0, 1, 1], 3),
  ([3, 1, 1, 1, 1, 0, 0, 1, 0, 1], 2),
  ([3, 1, 1, 1, 1, 0, 0, 1, 1, 0], 1),
  ([3, 1, 1, 1, 1, 1, 0, 0, 1, 0], 2),
  ([3, 1, 1, 1, 2, 0, 0, 0, 1, 0], 1),
  ([3, 2, 0, 1, 0, 0, 0, 1, 1, 1], 1),
  ([3, 2, 0, 1, 0, 1, 0, 1, 1, 0], 1),
  ([3, 2, 0, 1, 1, 0, 0, 0, 1, 1], 1),
  ([3, 2, 0, 1, 1, 1, 0, 0, 1, 0], 1),
  ([3, 2, 1, 0, 0, 0, 0, 1, 1, 1], 1),
  ([3, 2, 1, 0, 0, 1, 0, 1, 0, 1], 1),
  ([3, 2, 1, 0, 0, 1, 0, 1, 1, 0], 2),
  ([3, 2, 1, 0, 1, 1, 0, 0, 1, 0], 1),
  ([3, 2, 1, 1, 0, 0, 0, 0, 1, 1], 1),
  ([3, 2, 1, 1, 0, 0, 0, 1, 0, 1], 1),
  ([3, 2, 1, 1, 0, 0, 0, 1, 1, 0], 1),
  ([3, 2, 1, 1, 0, 1, 0, 0, 1, 0], 1),
  ([3, 2, 1, 1, 1, 0, 0, 0, 1, 0], 1)]
-- F1: certificate polynomial with one coefficient changed
example : idOK [4, 3, 2, 2, 3, 2, 1, 2, 2, 2] 9 [(1, [add (var 10 1) (var 10 4), dvar 6 (a6NINE)]), (-1, [at0 6 (a6NINE)]), (-1, [PME_forged])] = false := by decide +kernel
-- F2: clamping the wrong species (ME) does not give a positive polynomial
example : allPos (at0 6 a6NINE) = false := by decide +kernel
-- F3: wrong multiplier for the ME identity (hMp + hE instead of hM + hE)
example : idOK [4, 3, 2, 2, 3, 2, 1, 2, 2, 2] 9 [(1, [add (var 10 2) (var 10 4), dvar 6 (a6NINE)]), (-1, [at0 6 (a6NINE)]), (-1, [PME_NINE])] = false := by decide +kernel
-- F4: too few bits per Kronecker digit
example : idOK [4, 3, 2, 2, 3, 2, 1, 2, 2, 2] 3 [(1, [add (var 10 1) (var 10 4), dvar 6 (a6NINE)]), (-1, [at0 6 (a6NINE)]), (-1, [PME_NINE])] = false := by decide +kernel
-- F5: degree box too small
example : idOK [4, 2, 2, 2, 2, 2, 1, 2, 2, 2] 9 [(1, [add (var 10 1) (var 10 4), dvar 6 (a6NINE)]), (-1, [at0 6 (a6NINE)]), (-1, [PME_NINE])] = false := by decide +kernel
-- F6: a mutated network (MpF -> M + F replaced by MpF -> Mp + F) has a different a6
def NINEbad : Net := { NINE with rx := nineRx.set 7 ([8], [1, 4]) }
example : (coeffF NINEbad 6 == a6NINE) = false := by decide +kernel
-- F7: MppF clamp is not positive in NINE_R either
example : allPos (at0 12 a6NINER) = false := by decide +kernel
