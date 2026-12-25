import NineA5
import NineA6
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false

namespace HSign
/-Limit fold lemma for X = M and X = Mpp on NINE: with `d_k = d a_k / d h_X`
 (`a_k = coeffF NINE k`), `sigma * d5 - d6` has no negative coefficient and is nonzero, so `d6 = 0 => d5 > 0`.
 sigma = f (hMpp + hF + hMppF) for M; hM + hE + hME for Mpp. -/
def sigLimM : Poly := mul (var 10 0) (add (add (var 10 3) (var 10 5)) (var 10 8))   -- f (hMpp + hF + hMppF)
def sigLimMpp : Poly := add (add (var 10 1) (var 10 4)) (var 10 6)   -- hM + hE + hME
/-- limit fold lemma, X = M: `sigma * d5 - d6` has no negative coefficient and is nonzero; so `d6 = 0 => d5 > 0`. -/
theorem limitFoldM_NINE : (allPos sigLimM && allNonneg (sub (mul sigLimM (dvar 1 (coeffF NINE 5))) (dvar 1 (coeffF NINE 6))) && !(sub (mul sigLimM (dvar 1 (coeffF NINE 5))) (dvar 1 (coeffF NINE 6))).isEmpty) = true := by
  rw [a5NINE_eq, a6NINE_eq]; decide +kernel
/-- limit fold lemma, X = Mpp: `sigma * d5 - d6` has no negative coefficient and is nonzero; so `d6 = 0 => d5 > 0`. -/
theorem limitFoldMpp_NINE : (allPos sigLimMpp && allNonneg (sub (mul sigLimMpp (dvar 3 (coeffF NINE 5))) (dvar 3 (coeffF NINE 6))) && !(sub (mul sigLimMpp (dvar 3 (coeffF NINE 5))) (dvar 3 (coeffF NINE 6))).isEmpty) = true := by
  rw [a5NINE_eq, a6NINE_eq]; decide +kernel
end HSign
