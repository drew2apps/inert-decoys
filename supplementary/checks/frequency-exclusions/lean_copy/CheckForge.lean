import S11Clamp
import S11Limit
set_option maxRecDepth 100000
set_option maxHeartbeats 0
namespace HSign
/-! check `frequency-exclusions` (independent checks) forgeries; each `= false` must be provable. -/
-- mu dropped: sigma*b5 alone is not nonnegative (b6 really is used)
example : clampOK 1 sigM [] a5NINE a6NINE = false := by decide +kernel
-- ME certificate applied to MppF (index 8) without mirroring
example : clampOK 8 sigME muME a5NINE a6NINE = false := by decide +kernel
-- MppF certificate applied to ME
example : clampOK 6 sigMppF muMppF a5NINE a6NINE = false := by decide +kernel
-- M certificate with sigma missing hME
example : clampOK 1 (hv 4) (one 10) a5NINE a6NINE = false := by decide +kernel
-- limit lemma with clamped Mpp index for M sigma
example : allNonneg (sub (mul sigLimM (dvar 3 a5NINE)) (dvar 3 a6NINE)) = false := by decide +kernel
-- b5 of M is not all positive (needs the certificate)
example : allPos (at0 1 a5NINE) = false := by decide +kernel
end HSign
