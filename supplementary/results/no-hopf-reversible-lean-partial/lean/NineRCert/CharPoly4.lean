import NineRCert.CharPoly
set_option Elab.async false
set_option maxRecDepth 100000
namespace NineRCert
/-- charCoeff 4 (sum of the 4x4 principal minors of −J) equals the input `c4` -/
theorem charCoeff_4 : charCoeff 4 = c4 := by decide +kernel
end NineRCert
