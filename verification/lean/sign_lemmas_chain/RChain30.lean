import RChainBase
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
namespace HSign
theorem chainR30 : chR30.foldl stR LR29 = LR30 := by decide +kernel
end HSign
