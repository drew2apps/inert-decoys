import RChainBase
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
namespace HSign
theorem chainR23 : chR23.foldl stR LR22 = LR23 := by decide +kernel
end HSign
