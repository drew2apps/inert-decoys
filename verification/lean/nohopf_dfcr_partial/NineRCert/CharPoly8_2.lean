import NineRCert.CharPoly
set_option Elab.async false
set_option maxRecDepth 100000
namespace NineRCert
/-- the 8x8 principal minors of −J for subsets 6..8 (in `subsets` order) are all zero -/
theorem minors8_2 : (((subsets 8 (List.range 9)).drop 6).take 3).all (fun S => (detP 8 (principal S)).isEmpty) = true := by decide +kernel
end NineRCert
