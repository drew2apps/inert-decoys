import NineRCert.CharPoly
set_option Elab.async false
set_option maxRecDepth 100000
namespace NineRCert
/-- charCoeff 1 (sum of the 1x1 principal minors of −J) equals the input `c1` -/
theorem charCoeff_1 : charCoeff 1 = c1 := by decide +kernel
end NineRCert
