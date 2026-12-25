import RChainBase
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
namespace HSign
theorem chainR16 : chR16.foldl stR LR15 = LR16 := by decide +kernel
end HSign
