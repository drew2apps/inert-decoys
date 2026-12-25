import NineCert
set_option maxRecDepth 100000
namespace NineCert
/-- Forged Δ3 slice (slice 0 minus 1): the digit check must reject it. Kept behind a name so a
failure message prints `flip2Val = true`, not the 12 MB integer. -/
def flip2Val : Bool := digitsNonneg0 (sD3.getD 0 0 - 1) slots8
example : flip2Val = true := by decide +kernel
end NineCert
