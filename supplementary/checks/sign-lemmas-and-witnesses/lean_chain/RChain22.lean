import RChainBase
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
namespace HSign
theorem chainR22 : chR22.foldl stR LR21 = LR22 := by decide +kernel
end HSign
