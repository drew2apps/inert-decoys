import NineRCert.CharPoly
set_option Elab.async false
set_option maxRecDepth 100000
namespace NineRCert
/-- charCoeff 5 (sum of the 5x5 principal minors of −J) equals the input `c5` -/
theorem charCoeff_5 : charCoeff 5 = c5 := by decide +kernel
end NineRCert
