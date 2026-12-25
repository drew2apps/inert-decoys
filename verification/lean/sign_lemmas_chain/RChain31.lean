import RChainBase
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
namespace HSign
theorem chainR31 : chR31.foldl stR LR30 = LR31 := by decide +kernel
end HSign
