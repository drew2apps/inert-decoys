import RChainBase
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
namespace HSign
theorem chainR4 : chR4.foldl stR LR3 = LR4 := by decide +kernel
end HSign
