import NineCert.SPoly
import NineCert.Data
/-Δ1 = c1: all 12 coefficients positive. -/
namespace NineCert
theorem c1_pos : (wf c1 && allPos c1 && c1.length == 12) = true := by decide +kernel
end NineCert
