import RChainBase
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
namespace HSign
theorem chainR13 : chR13.foldl stR LR12 = LR13 := by decide +kernel
end HSign
