import RChainBase
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
namespace HSign
theorem chainR40 : chR40.foldl stR LR39 = LR40 := by decide +kernel
end HSign
