import RChainBase
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
namespace HSign
theorem chainR15 : chR15.foldl stR LR14 = LR15 := by decide +kernel
end HSign
