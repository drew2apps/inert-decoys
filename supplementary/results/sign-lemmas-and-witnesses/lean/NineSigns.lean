import NineA6
import NineA5
import NineCerts
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false

namespace HSign
/-Sign lemmas behind Corollary D1 for NINE. Every statement is about
 `coeffF NINE k`, the kernel-computed Cauchy–Binet coefficients of the characteristic polynomial. -/
/-- clamping MpE: `a6 |_{h_MpE = 0}` is nonzero with only positive coefficients -/
theorem clampMpE_NINE : allPos (at0 7 (coeffF NINE 6)) = true := by
  rw [a6NINE_eq]; decide +kernel
/-- clamping MpF: `a6 |_{h_MpF = 0}` is nonzero with only positive coefficients -/
theorem clampMpF_NINE : allPos (at0 9 (coeffF NINE 6)) = true := by
  rw [a6NINE_eq]; decide +kernel
/-- `a6` is affine in h_ME and `(h_M + h_E) * d a6/d h_ME - a6|_{h_ME=0} = P` with `P` having only positive
 coefficients. So `a6|_{h_ME=0} > 0` forces `a6 > 0`: at a saddle the clamped determinant is `<= 0`. -/
theorem neverME_NINE : ((coeffF NINE 6).all (fun t => t.1.getD 6 0 ≤ 1) && allPos PME_NINE
    && idOK [4, 3, 2, 2, 3, 2, 1, 2, 2, 2] 9 [(1, [add (var 10 1) (var 10 4), dvar 6 (coeffF NINE 6)]), (-1, [at0 6 (coeffF NINE 6)]), (-1, [PME_NINE])]) = true := by
  rw [a6NINE_eq]; decide +kernel
/-- `a6` is affine in h_MppF and `(h_Mpp + h_F) * d a6/d h_MppF - a6|_{h_MppF=0} = P` with `P` having only positive
 coefficients. So `a6|_{h_MppF=0} > 0` forces `a6 > 0`: at a saddle the clamped determinant is `<= 0`. -/
theorem neverMppF_NINE : ((coeffF NINE 6).all (fun t => t.1.getD 8 0 ≤ 1) && allPos PMppF_NINE
    && idOK [4, 2, 2, 3, 2, 3, 2, 2, 1, 2] 9 [(1, [add (var 10 3) (var 10 5), dvar 8 (coeffF NINE 6)]), (-1, [at0 8 (coeffF NINE 6)]), (-1, [PMppF_NINE])]) = true := by
  rw [a6NINE_eq]; decide +kernel
/-- every negative coefficient of `a6` is on a monomial containing both h_MpE and h_MpF -/
theorem a6neg_NINE : (coeffF NINE 6).all (fun t => decide (t.2 > 0) || (decide (t.1.getD 7 0 > 0) && decide (t.1.getD 9 0 > 0))) = true := by
  rw [a6NINE_eq]; decide +kernel
/-- Lemma A5: `f c1 c3 a5 = P + a6 (c1 + f c3)` with `P` nonzero, all coefficients positive;
 `c1 = hM + hE + hME`, `c3 = hMpp + hF + hMppF`. On the positive orthant: `a6 >= 0 => a5 > 0`. -/
theorem lemmaA5_NINE : (allPos PA5_NINE && idOK [5, 3, 2, 3, 3, 3, 3, 2, 3, 2] 13 [(1, [var 10 0, add (add (var 10 1) (var 10 4)) (var 10 6), add (add (var 10 3) (var 10 5)) (var 10 8), coeffF NINE 5]), (-1, [coeffF NINE 6, add (add (var 10 1) (var 10 4)) (var 10 6)]), (-1, [coeffF NINE 6, var 10 0, add (add (var 10 3) (var 10 5)) (var 10 8)]), (-1, [PA5_NINE])]) = true := by
  rw [a5NINE_eq, a6NINE_eq]; decide +kernel
end HSign
