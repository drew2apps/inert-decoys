import Wit_NINE_MpE
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
open HWit
/-! check `sign-lemmas-and-witnesses` (independent check) forged / spot tests for WitLib. Each `example` states the expected value. -/
def w := w_NINE_MpE
-- V1 Bareiss with pivoting: known determinants
example : detI [[0, 1], [1, 0]] = -1 := by decide +kernel
example : detI [[0, 0, 1], [0, 1, 0], [1, 0, 0]] = -1 := by decide +kernel
example : detI [[2, 4, 1], [1, 2, 3], [0, 1, 1]] = -5 := by decide +kernel
example : detI [[0, 2, 0, 0], [0, 0, 3, 0], [0, 0, 0, 5], [7, 0, 0, 0]] = -210 := by decide +kernel
example : detI [[1, 2], [2, 4]] = 0 := by decide +kernel
-- V2 Hurwitz test refuses l^3 + l^2 + l + 2 (positive coefficients, two roots in the right half plane)
example : (List.range 3).all (fun k => decide (detI (hurwitzMat [2, 1, 1, 1] (k + 1)) > 0)) = false := by decide +kernel
example : (List.range 3).all (fun k => decide (detI (hurwitzMat [1, 3, 3, 1] (k + 1)) > 0)) = true := by decide +kernel
-- V3 R computed on the wrong species set (X kept, ME dropped) is refused
example : check { w with keep := [0, 1, 2, 3, 4, 6, 7, 8] } = false := by decide +kernel
-- V4 one conservation law too many claimed (c = 5, with one more zero factored into G)
example : check { w with c := w.c + 1, G := w.G.tail } = false := by decide +kernel
-- V5 a flux vector that is not a steady state (first two fluxes swapped with the third)
example : check { w with FL := (w.FL.getD 2 1) :: w.FL.tail } = false := by decide +kernel
