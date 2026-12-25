import NineLits
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false

namespace HSign
/-- `a_5` of NINE computed in the kernel by Cauchy–Binet from the reaction list -/
theorem a5NINE_eq : coeffF NINE 5 = a5NINE := by decide +kernel
end HSign
