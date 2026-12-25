import Wit_NINE_MpE
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
open HWit
/-! Forged witness certificates: each must evaluate to `false`. Not part of the library. -/
def w := w_NINE_MpE
-- W1 a coefficient of G changed (identity at t = 0..n fails)
example : check { w with G := (w.G.headD 0 + 1) :: w.G.tail } = false := by decide +kernel
-- W2 another frequency
example : check { w with wn := w.wn + 1 } = false := by decide +kernel
-- W3 one zero eigenvalue fewer claimed
example : check { w with c := w.c - 1, G := 0 :: w.G } = false := by decide +kernel
-- W4 R not the clamped determinant
example : check { w with R := (w.R.headD 0 + 1) :: w.R.tail } = false := by decide +kernel
-- W5 a conservation vector that is not in the left kernel
example : check { w with Zv := ((w.Zv.headD []).set 0 ((w.Zv.headD []).headD 0 + 1)) :: w.Zv.tail } = false := by decide +kernel
-- W6 an unstable G (sign of the constant term flipped, s adjusted would not help)
example : check { w with G := (-(w.G.headD 0)) :: w.G.tail, s := -w.s } = false := by decide +kernel
-- W7 a perturbed concentration
example : check { w with XA := (w.XA.headD 0 + 1) :: w.XA.tail } = false := by decide +kernel
-- W8 transversality with the wrong sign
example : decide (transNum w < 0) = false := by decide +kernel
