import NineRCert.CharPoly
set_option Elab.async false
set_option maxRecDepth 100000
namespace NineRCert
/-- charCoeff 2 (sum of the 2x2 principal minors of −J) equals the input `c2` -/
theorem charCoeff_2 : charCoeff 2 = c2 := by decide +kernel
end NineRCert
