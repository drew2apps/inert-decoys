import RChainBase
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
namespace HSign
theorem chainR33 : chR33.foldl stR LR32 = LR33 := by decide +kernel
end HSign
