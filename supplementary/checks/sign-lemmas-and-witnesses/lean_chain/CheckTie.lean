import RChainMain
import NineRSigns
import NineSigns
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
namespace HSign
/-! check `sign-lemmas-and-witnesses` (independent check): study `sign-lemmas-and-witnesses`'s NINE_R sign lemmas, restated about the kernel-computed `coeffF NINE_R 6`. -/
theorem clampMpE_NINER_net : allPos (at0 11 (coeffF NINE_R 6)) = true := by rw [a6NINER_eq]; exact clampMpE_NINER
theorem clampMpF_NINER_net : allPos (at0 13 (coeffF NINE_R 6)) = true := by rw [a6NINER_eq]; exact clampMpF_NINER
theorem a6neg_NINER_net : (coeffF NINE_R 6).all (fun t => decide (t.2 > 0) || (decide (t.1.getD 11 0 > 0) && decide (t.1.getD 13 0 > 0))) = true := by
  rw [a6NINER_eq]; decide +kernel
theorem neverME_NINER_net : ((coeffF NINE_R 6).all (fun t => t.1.getD 10 0 ≤ 1) && allPos PME_NINER
    && idOK [4, 2, 2, 2, 2, 3, 2, 2, 3, 2, 1, 2, 2, 2] 13 [(1, [add (var 14 5) (var 14 8), dvar 10 (coeffF NINE_R 6)]), (-1, [at0 10 (coeffF NINE_R 6)]), (-1, [PME_NINER])]) = true := by
  rw [a6NINER_eq]; exact neverME_NINER
theorem neverMppF_NINER_net : ((coeffF NINE_R 6).all (fun t => t.1.getD 12 0 ≤ 1) && allPos PMppF_NINER
    && idOK [4, 2, 2, 2, 2, 2, 2, 3, 2, 3, 2, 2, 1, 2] 13 [(1, [add (var 14 7) (var 14 9), dvar 12 (coeffF NINE_R 6)]), (-1, [at0 12 (coeffF NINE_R 6)]), (-1, [PMppF_NINER])]) = true := by
  rw [a6NINER_eq]; exact neverMppF_NINER
/-- the convex flux parametrisation typed in `Nets.lean` is a steady-state flux: `N · flux = 0` as polynomials -/
def fluxSS (G : Net) : Bool :=
  (Nmat G).all (fun row => (row.zip G.flux).foldl (fun acc (a, p) => add acc (scale a p)) [] == [])
theorem fluxSS_NINE : fluxSS NINE = true := by decide +kernel
theorem fluxSS_NINER : fluxSS NINE_R = true := by decide +kernel
end HSign
open HSign
-- G0: the mutated flux assignment of G1 is not a steady-state flux
example : fluxSS { NINE with flux := [var 10 0, one 10, var 10 0, var 10 0, var 10 0, var 10 0, one 10, one 10] } = false := by decide +kernel
-- check `sign-lemmas-and-witnesses` forged inputs (each must evaluate to false)
-- G1: NINE with the convex flux of reaction 0 changed (1 -> f): Cauchy-Binet output differs from the literal
def NINEflux : Net := { NINE with flux := [var 10 0, one 10, var 10 0, var 10 0, var 10 0, var 10 0, one 10, one 10] }
example : (coeffF NINEflux 6 == a6NINE) = false := by decide +kernel
-- G2: NINE_R with the reverse of ME binding dropped
-- (one chunk only: the full Cauchy-Binet sum for a mutated NINE_R exceeds memory in one process)
-- G2: NINE_R with the flux of MpE -> Mpp + E changed from f to 1: chunk 9 of the chain no longer matches
def NINERmut : Net := { NINE_R with flux := NINE_R.flux.set 3 (one 14) }
example : (chR9.foldl (stepB (colN NINERmut) (colY NINERmut) NINERmut.flux NINERmut.nv NINERmut.hoff 6 (subsets NINERmut.rx.length 6)) LR8 == LR9) = false := by decide +kernel
-- G3: Kronecker wrap-around: x1 - 2^9 = 0 is false, its image under enc (bits 9) is 0, idOK must refuse (coefficient bound)
example : (enc 9 (weights [2, 2]) (sub (var 2 0) (scale 512 (one 2))) == 0) = true := by decide +kernel
example : idOK [2, 2] 9 [(1, [var 2 0]), (-512, [one 2])] = false := by decide +kernel
-- G4: degree-box aliasing: x0^2 - x1 = 0 is false, enc with radix 2 aliases it to 0; idOK must refuse (box)
example : (enc 4 (weights [2, 2]) (sub (mul (var 2 0) (var 2 0)) (var 2 1)) == 0) = true := by decide +kernel
example : idOK [2, 2] 4 [(1, [var 2 0, var 2 0]), (-1, [var 2 1])] = false := by decide +kernel
-- G5: monomial of the wrong length smuggled into a certificate
example : idOK [2, 2] 4 [(1, [[([1], 1)]]), (-1, [var 2 0])] = false := by decide +kernel
-- G6: the NINE_R MppF clamp with the wrong index (ME instead of MpE) is not positive
example : allPos (at0 10 (coeffF NINE_R 6)) = false := by rw [a6NINER_eq]; decide +kernel
