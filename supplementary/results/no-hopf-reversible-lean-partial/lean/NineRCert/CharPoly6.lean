import NineRCert.CharPoly
set_option Elab.async false
set_option maxRecDepth 100000
namespace NineRCert
/-- charCoeff 6 (sum of the 6x6 principal minors of −J) equals the input `c6` -/
theorem charCoeff_6 : charCoeff 6 = c6 := by decide +kernel
end NineRCert
