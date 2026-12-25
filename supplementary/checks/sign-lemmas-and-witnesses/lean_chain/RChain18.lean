import RChainBase
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
namespace HSign
theorem chainR18 : chR18.foldl stR LR17 = LR18 := by decide +kernel
end HSign
