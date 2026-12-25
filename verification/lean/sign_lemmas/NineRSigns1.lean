import NineCerts
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false

namespace HSign
/-NINE_R sign lemma, stated for the literal `a6NINER`: kernel-checked for the
 statement about the literal; `a6NINER = a6` of NINE_R is checked by two Python implementations only. -/
/-- clamping MpF: `a6 |_{h_MpF = 0}` is nonzero with only positive coefficients -/
theorem clampMpF_NINER : allPos (at0 13 (a6NINER)) = true := by
  decide +kernel
end HSign
