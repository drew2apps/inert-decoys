import S11Limit
set_option maxRecDepth 100000
set_option maxHeartbeats 0
namespace HSign
/-! Forged limit-fold inputs; each `= false` must be provable (not part of the library). -/
-- Mpp's sigma used for M
example : allNonneg (sub (mul sigLimMpp (dvar 1 a5NINE)) (dvar 1 a6NINE)) = false := by decide +kernel
-- sigma dropped (d5 alone is not >= d6 coefficientwise)
example : allNonneg (sub (dvar 1 a5NINE) (dvar 1 a6NINE)) = false := by decide +kernel
-- clamping instead of the limit (b5, b6 in place of d5, d6) with the limit sigma
example : allNonneg (sub (mul sigLimM (at0 1 a5NINE)) (at0 1 a6NINE)) = false := by decide +kernel
end HSign
