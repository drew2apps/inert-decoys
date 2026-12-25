import RChainBase
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
namespace HSign
theorem chainR24 : chR24.foldl stR LR23 = LR24 := by decide +kernel
end HSign
