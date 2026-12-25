import RChainBase
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
namespace HSign
theorem chainR34 : chR34.foldl stR LR33 = LR34 := by decide +kernel
end HSign
