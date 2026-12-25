import RChainBase
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
namespace HSign
theorem chainR35 : chR35.foldl stR LR34 = LR35 := by decide +kernel
end HSign
