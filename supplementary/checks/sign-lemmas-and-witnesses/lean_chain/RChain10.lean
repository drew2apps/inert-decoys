import RChainBase
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
namespace HSign
theorem chainR10 : chR10.foldl stR LR9 = LR10 := by decide +kernel
end HSign
