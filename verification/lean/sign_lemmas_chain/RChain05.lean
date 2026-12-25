import RChainBase
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
namespace HSign
theorem chainR5 : chR5.foldl stR LR4 = LR5 := by decide +kernel
end HSign
