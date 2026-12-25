import RChainBase
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
namespace HSign
theorem chainR7 : chR7.foldl stR LR6 = LR7 := by decide +kernel
end HSign
