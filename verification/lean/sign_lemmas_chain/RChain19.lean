import RChainBase
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
namespace HSign
theorem chainR19 : chR19.foldl stR LR18 = LR19 := by decide +kernel
end HSign
