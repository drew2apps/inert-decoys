import SignLib
/-! Species order: 0 M, 1 Mp, 2 Mpp, 3 E, 4 F, 5 ME, 6 MpE, 7 MppF, 8 MpF. -/
namespace HSign
/-- NINE: variables [f, hM, hMp, hMpp, hE, hF, hME, hMpE, hMppF, hMpF]; cycle fluxes 1 (M-side) and f. -/
def nineRx : List (List Nat × List Nat) :=
  [([0, 3], [5]), ([5], [1, 3]), ([1, 3], [6]), ([6], [2, 3]),
   ([2, 4], [7]), ([7], [1, 4]), ([1, 4], [8]), ([8], [0, 4])]
def NINE : Net :=
  { nsp := 9, nv := 10, hoff := 1, rx := nineRx,
    flux := [one 10, one 10, var 10 0, var 10 0, var 10 0, var 10 0, one 10, one 10] }
/-- NINE_R: variables [f, r1, r2, r3, r4, hM, ..., hMpF]; reverse bindings with fluxes r1..r4. -/
def NINE_R : Net :=
  { nsp := 9, nv := 14, hoff := 5,
    rx := nineRx ++ [([5], [0, 3]), ([6], [1, 3]), ([7], [2, 4]), ([8], [1, 4])],
    flux := [add (one 14) (var 14 1), one 14, add (var 14 0) (var 14 2), var 14 0,
             add (var 14 0) (var 14 3), var 14 0, add (one 14) (var 14 4), one 14,
             var 14 1, var 14 2, var 14 3, var 14 4] }
end HSign
