import NineCerts
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false

namespace HSign
/-NINE_R sign lemma, stated for the literal `a6NINER`: kernel-checked for the
 statement about the literal; `a6NINER = a6` of NINE_R is checked by two Python implementations only. -/
/-- clamping MpE: `a6 |_{h_MpE = 0}` is nonzero with only positive coefficients -/
theorem clampMpE_NINER : allPos (at0 11 (a6NINER)) = true := by
  decide +kernel
end HSign
