import RChainBase
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
namespace HSign
theorem chainR8 : chR8.foldl stR LR7 = LR8 := by decide +kernel
end HSign
