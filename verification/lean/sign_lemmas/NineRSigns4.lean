import NineCerts
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false

namespace HSign
/-NINE_R sign lemma, stated for the literal `a6NINER`: kernel-checked for the
 statement about the literal; `a6NINER = a6` of NINE_R is checked by two Python implementations only. -/
/-- every negative coefficient of `a6` is on a monomial containing both h_MpE and h_MpF -/
theorem a6neg_NINER : (a6NINER).all (fun t => decide (t.2 > 0) || (decide (t.1.getD 11 0 > 0) && decide (t.1.getD 13 0 > 0))) = true := by
  decide +kernel
end HSign
