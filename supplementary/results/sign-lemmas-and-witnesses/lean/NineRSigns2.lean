import NineCerts
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false

namespace HSign
/-NINE_R sign lemma, stated for the literal `a6NINER`: kernel-checked for the
 statement about the literal; `a6NINER = a6` of NINE_R is checked by two Python implementations only. -/
/-- `a6` is affine in h_ME and `(h_M + h_E) * d a6/d h_ME - a6|_{h_ME=0} = P` with `P` having only positive
 coefficients. So `a6|_{h_ME=0} > 0` forces `a6 > 0`: at a saddle the clamped determinant is `<= 0`. -/
theorem neverME_NINER : ((a6NINER).all (fun t => t.1.getD 10 0 ≤ 1) && allPos PME_NINER
    && idOK [4, 2, 2, 2, 2, 3, 2, 2, 3, 2, 1, 2, 2, 2] 13 [(1, [add (var 14 5) (var 14 8), dvar 10 (a6NINER)]), (-1, [at0 10 (a6NINER)]), (-1, [PME_NINER])]) = true := by
  decide +kernel
end HSign
