import RChainBase
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
namespace HSign
theorem chainR11 : chR11.foldl stR LR10 = LR11 := by decide +kernel
end HSign
