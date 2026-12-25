import NineRCert.CharPoly8_0
import NineRCert.CharPoly8_1
import NineRCert.CharPoly8_2
/-Combines the chunk theorems `minors8_j` (each a `decide +kernel` in its own
file, to bound kernel memory) into `charCoeff 8 = []`. -/
set_option maxRecDepth 100000
namespace NineRCert
theorem subsets8_len : (subsets 8 (List.range 9)).length = 9 := by decide
theorem minors8_split (L : List (List Nat)) (i j : Nat) (hij : i + 3 = j) :
    (L.drop i).all (fun S => (detP 8 (principal S)).isEmpty) = (((L.drop i).take 3).all (fun S => (detP 8 (principal S)).isEmpty) && (L.drop j).all (fun S => (detP 8 (principal S)).isEmpty)) := by
  subst hij
  conv => lhs; rw [← List.take_append_drop 3 (L.drop i)]
  rw [List.all_append, List.drop_drop]
/-- all 8x8 principal minors of −J vanish -/
theorem minors8_all : (subsets 8 (List.range 9)).all (fun S => (detP 8 (principal S)).isEmpty) = true := by
  have hend : (subsets 8 (List.range 9)).drop 9 = [] := List.drop_eq_nil_of_le (Nat.le_of_eq subsets8_len)
  have h : ((subsets 8 (List.range 9)).drop 0).all (fun S => (detP 8 (principal S)).isEmpty) = true := by
    rw [minors8_split _ 0 3 rfl, minors8_0, Bool.true_and]
    rw [minors8_split _ 3 6 rfl, minors8_1, Bool.true_and]
    rw [minors8_split _ 6 9 rfl, minors8_2, Bool.true_and]
    rw [hend]; rfl
  simpa using h
/-- hence `charCoeff 8 = []` -/
theorem charCoeff_8 : charCoeff 8 = [] := sumList_map_nil _ (fun S => detP 8 (principal S)) minors8_all
end NineRCert
