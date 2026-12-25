import RChainBase
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
namespace HSign
theorem chainR41 : chR41.foldl stR LR40 = LR41 := by decide +kernel
end HSign
