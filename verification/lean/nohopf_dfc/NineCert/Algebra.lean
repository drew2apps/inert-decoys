/-!
# The generic algebra behind the NINE certificate (Lean core `grind`, no Mathlib)



For the monic degree-6 polynomial `λ^6 + c1 λ^5 + … + c6`, `hur c k` is the k×k Hurwitz matrix (entry (i, j), 1-based,
is `c_{2j−i}`, zero outside `0..6`), and `det` is the Laplace-expansion determinant. We prove, over any commutative
ring:
* `hur_det2 … hur_det5`: Vassena's recursive formulas (4.4) for Δ2..Δ5 are the Hurwitz determinants;
* `ident_411`: with `c5 = P5 − N5`, `c6 = P6 − N6`, Vassena's identity (4.11)
 `P6 Δ5 = (N6 P5 − N5 P6) Δ4 + c6 (T + N5 B2+)` with `T = P5 Δ4 − P6 B1+ − N5 B2+`;
* `delta5_pos`: over any linearly ordered commutative ring (ℤ, ℚ, ℝ, …), if `P6, N6 P5 − N5 P6, Δ4, c6, T, N5, B2+`
 are all `> 0` then `Δ5 > 0`.
-/
namespace NineCert.Algebra
open Lean.Grind

variable {α : Type} [CommRing α]

def minor (m : List (List α)) (j : Nat) : List (List α) := (m.drop 1).map (fun r => r.eraseIdx j)

/-- determinant by Laplace expansion along the first row (`n` = size) -/
def det : Nat → List (List α) → α
  | 0, _ => 1
  | n + 1, m => ((List.range (n + 1)).map (fun j =>
      (if j % 2 = 0 then (1 : α) else -1) * (m.headD []).getD j 0 * det n (minor m j))).foldr (· + ·) 0

/-- k×k Hurwitz matrix of `λ^6 + c1 λ^5 + … + c6`; entry (i, j) (1-based) is `c_{2j-i}` -/
def hur (c1 c2 c3 c4 c5 c6 : α) (k : Nat) : List (List α) :=
  (List.range k).map (fun i => (List.range k).map (fun j =>
    if 2 * (j + 1) ≥ i + 1 ∧ 2 * (j + 1) - (i + 1) ≤ 6 then
      [1, c1, c2, c3, c4, c5, c6].getD (2 * (j + 1) - (i + 1)) 0 else 0))

def D2f (c1 c2 c3 : α) : α := c1 * c2 - c3
def D3f (c1 c2 c3 c4 c5 : α) : α := c3 * D2f c1 c2 c3 - c1 ^ 2 * c4 + c1 * c5
def D4f (c1 c2 c3 c4 c5 c6 : α) : α :=
  c4 * (D3f c1 c2 c3 c4 c5 - c1 * c5) - c5 * (c2 * D2f c1 c2 c3 - 2 * c1 * c4) - c5 ^ 2 + c1 * c6 * D2f c1 c2 c3
def B1f (c1 c2 c3 c4 c5 c6 : α) : α :=
  c3 * D3f c1 c2 c3 c4 c5 - c1 * c5 * D2f c1 c2 c3 + c1 ^ 3 * c6
def D5f (c1 c2 c3 c4 c5 c6 : α) : α := c5 * D4f c1 c2 c3 c4 c5 c6 - c6 * B1f c1 c2 c3 c4 c5 c6
def B2f (c1 c2 c3 c4 P5 N5 P6 : α) : α :=
  P5 * (c2 * D2f c1 c2 c3 - 2 * c1 * c4 + P5 + (P5 - N5)) - c1 * P6 * (c1 * c2 - 2 * c3)
def Tf (c1 c2 c3 c4 P5 N5 P6 N6 : α) : α :=
  P5 * D4f c1 c2 c3 c4 (P5 - N5) (P6 - N6) - P6 * B1f c1 c2 c3 c4 (P5 - N5) (P6 - N6) -
    N5 * B2f c1 c2 c3 c4 P5 N5 P6

theorem hur_det2 (c1 c2 c3 c4 c5 c6 : α) : det 2 (hur c1 c2 c3 c4 c5 c6 2) = D2f c1 c2 c3 := by
  simp [det, hur, minor, D2f, List.range, List.range.loop]; grind
theorem hur_det3 (c1 c2 c3 c4 c5 c6 : α) : det 3 (hur c1 c2 c3 c4 c5 c6 3) = D3f c1 c2 c3 c4 c5 := by
  simp [det, hur, minor, D2f, D3f, List.range, List.range.loop]; grind
theorem hur_det4 (c1 c2 c3 c4 c5 c6 : α) : det 4 (hur c1 c2 c3 c4 c5 c6 4) = D4f c1 c2 c3 c4 c5 c6 := by
  simp [det, hur, minor, D2f, D3f, D4f, List.range, List.range.loop]; grind
theorem hur_det5 (c1 c2 c3 c4 c5 c6 : α) : det 5 (hur c1 c2 c3 c4 c5 c6 5) = D5f c1 c2 c3 c4 c5 c6 := by
  simp [det, hur, minor, D2f, D3f, D4f, B1f, D5f, List.range, List.range.loop]; grind

theorem ident_411 (c1 c2 c3 c4 P5 N5 P6 N6 : α) :
    P6 * D5f c1 c2 c3 c4 (P5 - N5) (P6 - N6) =
      (N6 * P5 - N5 * P6) * D4f c1 c2 c3 c4 (P5 - N5) (P6 - N6) +
        (P6 - N6) * (Tf c1 c2 c3 c4 P5 N5 P6 N6 + N5 * B2f c1 c2 c3 c4 P5 N5 P6) := by
  simp only [D5f, Tf, B2f, D4f, B1f, D3f, D2f]; grind

theorem pos_step [LE α] [LT α] [Std.LawfulOrderLT α] [Std.IsLinearOrder α] [OrderedRing α]
    (P6 D5 X D4 c6 Q : α) (h : P6 * D5 = X * D4 + c6 * Q) (hP6 : 0 < P6) (hX : 0 < X) (hD4 : 0 < D4)
    (hc6 : 0 < c6) (hQ : 0 < Q) : 0 < D5 := by
  have h1 := OrderedRing.mul_lt_mul_of_pos_left hD4 hX
  have h2 := OrderedRing.mul_lt_mul_of_pos_left hQ hc6
  by_cases hd : 0 < D5
  · exact hd
  · by_cases hz : D5 = 0
    · subst hz; grind
    · have hn : D5 < 0 := by grind
      have h3 := OrderedRing.mul_lt_mul_of_pos_left hn hP6
      grind

/-- Vassena's Lemma 4.4 step for NINE: the positivity of the listed quantities forces Δ5 = det of the 5×5 Hurwitz
matrix to be positive. -/
theorem delta5_pos [LE α] [LT α] [Std.LawfulOrderLT α] [Std.IsLinearOrder α] [OrderedRing α]
    (c1 c2 c3 c4 P5 N5 P6 N6 : α) (hP6 : 0 < P6) (hX : 0 < N6 * P5 - N5 * P6)
    (hD4 : 0 < det 4 (hur c1 c2 c3 c4 (P5 - N5) (P6 - N6) 4)) (hc6 : 0 < P6 - N6)
    (hT : 0 < Tf c1 c2 c3 c4 P5 N5 P6 N6) (hN5 : 0 < N5) (hB2 : 0 < B2f c1 c2 c3 c4 P5 N5 P6) :
    0 < det 5 (hur c1 c2 c3 c4 (P5 - N5) (P6 - N6) 5) := by
  rw [hur_det4] at hD4
  rw [hur_det5]
  have hNB := OrderedRing.mul_lt_mul_of_pos_left hB2 hN5
  have hQ : 0 < Tf c1 c2 c3 c4 P5 N5 P6 N6 + N5 * B2f c1 c2 c3 c4 P5 N5 P6 := by grind
  exact pos_step P6 _ _ _ _ _ (ident_411 c1 c2 c3 c4 P5 N5 P6 N6) hP6 hX hD4 hc6 hQ

end NineCert.Algebra
