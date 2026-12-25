import S11Clamp
set_option maxRecDepth 100000
set_option maxHeartbeats 0
namespace HSign
/-! Forged inputs: each must evaluate to `false` (checked by `decide +kernel` on `= false`). Not part of the library. -/
-- wrong species index (clamp hMpp with the M multiplier)
example : clampOK 3 sigM (one 10) a5NINE a6NINE = false := by decide +kernel
-- multiplier swapped with the E one
example : clampOK 1 sigE (one 10) a5NINE a6NINE = false := by decide +kernel
-- zero sigma
example : clampOK 1 [] (one 10) a5NINE a6NINE = false := by decide +kernel
-- mu too large (3 instead of 1)
example : clampOK 1 sigM (scale 3 (one 10)) a5NINE a6NINE = false := by decide +kernel
-- ME certificate without the f factor in mu
example : clampOK 6 sigME (add LME L5) a5NINE a6NINE = false := by decide +kernel
-- target replaced by a6 itself (b5 := b6)
example : clampOK 1 sigM (one 10) a6NINE a6NINE = false := by decide +kernel
-- d5 of M is NOT all positive
example : allPos (dvar 1 a5NINE) = false := by decide +kernel
end HSign
namespace HSign
-- note (not a forgery): the M multiplier also certifies X = Mp, where b5 is all positive anyway
example : clampOK 2 sigM (one 10) a5NINE a6NINE = true := by decide +kernel
end HSign
