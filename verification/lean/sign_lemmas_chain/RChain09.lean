import RChainBase
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
namespace HSign
theorem chainR9 : chR9.foldl stR LR8 = LR9 := by decide +kernel
end HSign
