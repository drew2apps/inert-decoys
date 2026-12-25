import RChainBase
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
namespace HSign
theorem chainR29 : chR29.foldl stR LR28 = LR29 := by decide +kernel
end HSign
