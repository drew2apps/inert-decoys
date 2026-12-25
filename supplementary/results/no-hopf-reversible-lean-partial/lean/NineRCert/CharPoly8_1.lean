import NineRCert.CharPoly
set_option Elab.async false
set_option maxRecDepth 100000
namespace NineRCert
/-- the 8x8 principal minors of −J for subsets 3..5 (in `subsets` order) are all zero -/
theorem minors8_1 : (((subsets 8 (List.range 9)).drop 3).take 3).all (fun S => (detP 8 (principal S)).isEmpty) = true := by decide +kernel
end NineRCert
