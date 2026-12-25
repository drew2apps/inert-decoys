import RChainBase
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
namespace HSign
theorem chainR39 : chR39.foldl stR LR38 = LR39 := by decide +kernel
end HSign
