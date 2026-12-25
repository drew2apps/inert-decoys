import RChainBase
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
namespace HSign
theorem chainR21 : chR21.foldl stR LR20 = LR21 := by decide +kernel
end HSign
