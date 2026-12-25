import NineLits
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false

namespace HSign
/-- `a_6` of NINE computed in the kernel by Cauchy–Binet from the reaction list -/
theorem a6NINE_eq : coeffF NINE 6 = a6NINE := by decide +kernel
end HSign
