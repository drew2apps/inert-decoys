import NineA6
import NineA5
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false

namespace HSign
/-Clamped fold lemma for NINE, every species X whose clamped determinant
`b6 = a6|_{h_X = 0}` can vanish: with `b5 = a5|_{h_X = 0}`,
 `sigma * b5 - mu * b6 = P`, `sigma` nonzero with positive coefficients, `P` nonzero with nonnegative coefficients.
On the positive orthant, `b6 = 0` then gives `sigma * b5 = P > 0`, so `b5 > 0`.
Variables (study `sign-lemmas-and-witnesses` order): 0 f, 1 hM, 2 hMp, 3 hMpp, 4 hE, 5 hF, 6 hME, 7 hMpE, 8 hMppF, 9 hMpF; cycle fluxes 1 and f.
`a5`, `a6` are the kernel-computed Cauchy–Binet coefficients `coeffF NINE k` (study `sign-lemmas-and-witnesses`, NineA5/NineA6). -/

def hv (i : Nat) : Poly := var 10 i
/-- the check: sigma positive and nonzero, P = sigma*b5 - mu*b6 nonnegative and nonzero -/
def clampOK (X : Nat) (sigma mu a5 a6 : Poly) : Bool :=
  let P := sub (mul sigma (at0 X a5)) (mul mu (at0 X a6))
  allPos sigma && allNonneg P && !P.isEmpty

def sigM : Poly := add (hv 4) (hv 6)                                     -- (hE + hME)
def sigE : Poly := add (hv 1) (hv 6)                                     -- (hM + hME)
def sigMpp : Poly := mul (hv 0) (add (hv 5) (hv 8))                       -- f (hF + hMppF)
def sigF : Poly := mul (hv 0) (add (hv 3) (hv 8))                         -- f (hMpp + hMppF)
def LME : Poly := add (hv 1) (hv 4)                                       -- hM + hE
def L5 : Poly := add (add (hv 3) (hv 5)) (hv 8)                           -- hMpp + hF + hMppF
def LMppF : Poly := add (hv 3) (hv 5)                                     -- hMpp + hF
def L1 : Poly := add (add (hv 1) (hv 4)) (hv 6)                           -- hM + hE + hME
def sigME : Poly := mul (hv 0) (mul LME L5)
def muME : Poly := add LME (mul (hv 0) L5)
def sigMppF : Poly := mul (hv 0) (mul LMppF L1)
def muMppF : Poly := add (mul (hv 0) LMppF) L1

theorem clampM_NINE : clampOK 1 sigM (one 10) (coeffF NINE 5) (coeffF NINE 6) = true := by
  rw [a5NINE_eq, a6NINE_eq]; decide +kernel
theorem clampE_NINE : clampOK 4 sigE (one 10) (coeffF NINE 5) (coeffF NINE 6) = true := by
  rw [a5NINE_eq, a6NINE_eq]; decide +kernel
theorem clampMpp_NINE : clampOK 3 sigMpp (one 10) (coeffF NINE 5) (coeffF NINE 6) = true := by
  rw [a5NINE_eq, a6NINE_eq]; decide +kernel
theorem clampF_NINE : clampOK 5 sigF (one 10) (coeffF NINE 5) (coeffF NINE 6) = true := by
  rw [a5NINE_eq, a6NINE_eq]; decide +kernel
theorem clampME_NINE : clampOK 6 sigME muME (coeffF NINE 5) (coeffF NINE 6) = true := by
  rw [a5NINE_eq, a6NINE_eq]; decide +kernel
theorem clampMppF_NINE : clampOK 8 sigMppF muMppF (coeffF NINE 5) (coeffF NINE 6) = true := by
  rw [a5NINE_eq, a6NINE_eq]; decide +kernel
/-- b5 of Mp has only positive coefficients (so b5 > 0 everywhere; no certificate needed) -/
theorem b5Mp_pos_NINE : allPos (at0 2 (coeffF NINE 5)) = true := by
  rw [a5NINE_eq]; decide +kernel
/-- d5 = d a5 / d h_ME (and d h_MppF) has only positive coefficients (used for the edge b6 < 0 = d6) -/
theorem d5ME_pos_NINE : allPos (dvar 6 (coeffF NINE 5)) = true := by
  rw [a5NINE_eq]; decide +kernel
theorem d5MppF_pos_NINE : allPos (dvar 8 (coeffF NINE 5)) = true := by
  rw [a5NINE_eq]; decide +kernel
end HSign
