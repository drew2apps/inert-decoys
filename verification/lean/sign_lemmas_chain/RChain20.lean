import RChainBase
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
namespace HSign
theorem chainR20 : chR20.foldl stR LR19 = LR20 := by decide +kernel
end HSign
