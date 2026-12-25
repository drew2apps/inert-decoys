import RChainBase
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
namespace HSign
theorem chainR28 : chR28.foldl stR LR27 = LR28 := by decide +kernel
end HSign
