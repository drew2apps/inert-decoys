import RChainBase
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
namespace HSign
theorem chainR36 : chR36.foldl stR LR35 = LR36 := by decide +kernel
end HSign
