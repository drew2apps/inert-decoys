import NineRCert.CharPoly7_0
import NineRCert.CharPoly7_1
import NineRCert.CharPoly7_2
import NineRCert.CharPoly7_3
import NineRCert.CharPoly7_4
import NineRCert.CharPoly7_5
/-Combines the chunk theorems `minors7_j` (each a `decide +kernel` in its own
file, to bound kernel memory) into `charCoeff 7 = []`. -/
set_option maxRecDepth 100000
namespace NineRCert
theorem subsets7_len : (subsets 7 (List.range 9)).length = 36 := by decide
theorem minors7_split (L : List (List Nat)) (i j : Nat) (hij : i + 6 = j) :
    (L.drop i).all (fun S => (detP 7 (principal S)).isEmpty) = (((L.drop i).take 6).all (fun S => (detP 7 (principal S)).isEmpty) && (L.drop j).all (fun S => (detP 7 (principal S)).isEmpty)) := by
  subst hij
  conv => lhs; rw [← List.take_append_drop 6 (L.drop i)]
  rw [List.all_append, List.drop_drop]
/-- all 7x7 principal minors of −J vanish -/
theorem minors7_all : (subsets 7 (List.range 9)).all (fun S => (detP 7 (principal S)).isEmpty) = true := by
  have hend : (subsets 7 (List.range 9)).drop 36 = [] := List.drop_eq_nil_of_le (Nat.le_of_eq subsets7_len)
  have h : ((subsets 7 (List.range 9)).drop 0).all (fun S => (detP 7 (principal S)).isEmpty) = true := by
    rw [minors7_split _ 0 6 rfl, minors7_0, Bool.true_and]
    rw [minors7_split _ 6 12 rfl, minors7_1, Bool.true_and]
    rw [minors7_split _ 12 18 rfl, minors7_2, Bool.true_and]
    rw [minors7_split _ 18 24 rfl, minors7_3, Bool.true_and]
    rw [minors7_split _ 24 30 rfl, minors7_4, Bool.true_and]
    rw [minors7_split _ 30 36 rfl, minors7_5, Bool.true_and]
    rw [hend]; rfl
  simpa using h
/-- hence `charCoeff 7 = []` -/
theorem charCoeff_7 : charCoeff 7 = [] := sumList_map_nil _ (fun S => detP 7 (principal S)) minors7_all
end NineRCert
