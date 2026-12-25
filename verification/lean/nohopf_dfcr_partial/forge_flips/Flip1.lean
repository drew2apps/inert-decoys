import NineRCert
set_option maxRecDepth 100000
namespace NineRCert
-- sanity flip of Forge F6: must be REJECTED by Lean
example : (g3 c6).all (fun t => digitsNonneg0 t.2 KB3 slots3) = true := by decide +kernel
end NineRCert
