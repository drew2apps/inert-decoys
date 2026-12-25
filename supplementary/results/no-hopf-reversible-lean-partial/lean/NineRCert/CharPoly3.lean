import NineRCert.CharPoly
set_option Elab.async false
set_option maxRecDepth 100000
namespace NineRCert
/-- charCoeff 3 (sum of the 3x3 principal minors of −J) equals the input `c3` -/
theorem charCoeff_3 : charCoeff 3 = c3 := by decide +kernel
end NineRCert
