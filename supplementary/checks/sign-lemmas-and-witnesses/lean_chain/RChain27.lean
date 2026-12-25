import RChainBase
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
namespace HSign
theorem chainR27 : chR27.foldl stR LR26 = LR27 := by decide +kernel
end HSign
