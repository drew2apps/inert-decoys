import RChainBase
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
namespace HSign
theorem chainR2 : chR2.foldl stR LR1 = LR2 := by decide +kernel
end HSign
