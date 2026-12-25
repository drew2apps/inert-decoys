import NineRCert.CharPoly
set_option Elab.async false
set_option maxRecDepth 100000
namespace NineRCert
/-- the 7x7 principal minors of −J for subsets 30..35 (in `subsets` order) are all zero -/
theorem minors7_5 : (((subsets 7 (List.range 9)).drop 30).take 6).all (fun S => (detP 7 (principal S)).isEmpty) = true := by decide +kernel
end NineRCert
