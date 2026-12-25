import NineRCert.CharPoly
set_option Elab.async false
set_option maxRecDepth 100000
namespace NineRCert
/-- charCoeff 9 (sum of the 9x9 principal minors of −J) equals zero (conservation laws) -/
theorem charCoeff_9 : charCoeff 9 = [] := by decide +kernel
end NineRCert
