import RChainBase
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
namespace HSign
theorem chainR25 : chR25.foldl stR LR24 = LR25 := by decide +kernel
end HSign
