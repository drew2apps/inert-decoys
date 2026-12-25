import Wit_NINE_MpE
open HWit
example : check { w_NINE_MpE with wn := w_NINE_MpE.wn + 1 } = true := by decide +kernel
