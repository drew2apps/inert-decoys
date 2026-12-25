import RChainBase
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
namespace HSign
theorem chainR6 : chR6.foldl stR LR5 = LR6 := by decide +kernel
end HSign
