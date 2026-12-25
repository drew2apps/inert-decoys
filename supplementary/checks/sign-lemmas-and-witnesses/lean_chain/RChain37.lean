import RChainBase
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
namespace HSign
theorem chainR37 : chR37.foldl stR LR36 = LR37 := by decide +kernel
end HSign
