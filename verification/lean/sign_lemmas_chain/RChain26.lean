import RChainBase
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
namespace HSign
theorem chainR26 : chR26.foldl stR LR25 = LR26 := by decide +kernel
end HSign
