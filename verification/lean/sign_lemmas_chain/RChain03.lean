import RChainBase
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
namespace HSign
theorem chainR3 : chR3.foldl stR LR2 = LR3 := by decide +kernel
end HSign
