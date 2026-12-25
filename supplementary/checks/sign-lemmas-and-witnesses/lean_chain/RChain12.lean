import RChainBase
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
namespace HSign
theorem chainR12 : chR12.foldl stR LR11 = LR12 := by decide +kernel
end HSign
