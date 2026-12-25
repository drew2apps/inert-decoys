import RChainBase
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
namespace HSign
theorem chainR38 : chR38.foldl stR LR37 = LR38 := by decide +kernel
end HSign
