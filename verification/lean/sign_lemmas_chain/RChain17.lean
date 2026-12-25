import RChainBase
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
namespace HSign
theorem chainR17 : chR17.foldl stR LR16 = LR17 := by decide +kernel
end HSign
