import NineRCert.SPoly
import NineRCert.Data
/-!
# NINE_R's Jacobian and its characteristic polynomial (definitions; theorems in `CharPolyK`)



Species order A, B, C, E, F, U, V, X, Y (indices 0..8). NINE_R (reversible binding) has the twelve reactions below.
For each reaction we list its reactants with the partial derivative of its rate with respect to that reactant,
written in study `no-hopf-reversible-certificate`'s 14 chart variables (key bits as in `Data.lean`): Vassena's symbols with
u2 = R1 u3, v5 = R2 v6, x8 = R3 x9, y11 = R4 y12, e1 = b10 (1+R1) s, e4 = b4 (1+R4) s, f10 = b10 (1+R2) r,
f7 = b4 (1+R3) r substituted (earlier study `no-hopf-reversible-certificate`'s parametrization of the positive steady-state set; see its REPORT.md).
`charCoeff k` is the sum of the k×k principal minors of `−J`, the coefficient of λ^(9−k) in det(λI − J).
The theorems check `charCoeff k = c_k` (k = 1..6, the inputs of `Data.lean`) and `charCoeff k = 0` (k = 7, 8, 9).
-/
set_option Elab.async false
set_option maxRecDepth 100000
namespace NineRCert

def v (i : Nat) : Poly := [(1 <<< (5 * i), 1)]
def one_ : Poly := [(0, 1)]
def a_ : Poly := v 0
def b4_ : Poly := v 1
def b10_ : Poly := v 2
def c_ : Poly := v 3
def s_ : Poly := v 4
def r_ : Poly := v 5
def u3_ : Poly := v 6
def v6_ : Poly := v 7
def x9_ : Poly := v 8
def y12_ : Poly := v 9
def R1_ : Poly := v 10
def R2_ : Poly := v 11
def R3_ : Poly := v 12
def R4_ : Poly := v 13

/-- (reactants, products, [(reactant, ∂rate/∂reactant)]) -/
def rxns : List (List Nat × List Nat × List (Nat × Poly)) :=
  [ ([0, 3], [5], [(0, a_), (3, mul (mul b10_ (add one_ R1_)) s_)]),  -- A + E → U (a, e1 = b10 (1+R1) s)
    ([5], [0, 3], [(5, mul R1_ u3_)]),                                  -- U → A + E (u2 = R1 u3)
    ([5], [1, 3], [(5, u3_)]),                                          -- U → B + E (u3)
    ([1, 3], [6], [(1, b4_), (3, mul (mul b4_ (add one_ R4_)) s_)]),   -- B + E → V (b4, e4 = b4 (1+R4) s)
    ([6], [1, 3], [(6, mul R2_ v6_)]),                                  -- V → B + E (v5 = R2 v6)
    ([6], [2, 3], [(6, v6_)]),                                          -- V → C + E (v6)
    ([2, 4], [7], [(2, c_), (4, mul (mul b4_ (add one_ R3_)) r_)]),    -- C + F → X (c, f7 = b4 (1+R3) r)
    ([7], [2, 4], [(7, mul R3_ x9_)]),                                  -- X → C + F (x8 = R3 x9)
    ([7], [1, 4], [(7, x9_)]),                                          -- X → B + F (x9)
    ([1, 4], [8], [(1, b10_), (4, mul (mul b10_ (add one_ R2_)) r_)]), -- B + F → Y (b10, f10 = b10 (1+R2) r)
    ([8], [1, 4], [(8, mul R4_ y12_)]),                                 -- Y → B + F (y11 = R4 y12)
    ([8], [0, 4], [(8, y12_)]) ]                                        -- Y → A + F (y12)

def stoich (reac prod : List Nat) (t : Nat) : Int :=
  Int.ofNat (prod.count t) - Int.ofNat (reac.count t)

def jac (t j : Nat) : Poly :=
  sumList (rxns.map (fun rx =>
    sumList (rx.2.2.map (fun d => if d.1 == j && !isZeroI (stoich rx.1 rx.2.1 t) then scale 0 (stoich rx.1 rx.2.1 t) d.2 else []))))

def negJ : List (List Poly) := (List.range 9).map (fun t => (List.range 9).map (fun j => neg (jac t j)))

def minorP (m : List (List Poly)) (j : Nat) : List (List Poly) := (m.drop 1).map (fun r => r.eraseIdx j)

/-- Laplace expansion along the first row, skipping zero entries -/
def detP : Nat → List (List Poly) → Poly
  | 0, _ => [(0, 1)]
  | n + 1, m => sumList ((List.range (n + 1)).map (fun j =>
      match (m.headD []).getD j [] with
      | [] => []
      | e => mul (scale 0 (if j % 2 == 0 then 1 else -1) e) (detP n (minorP m j))))

/-- k-element subsets of `l`, in order -/
def subsets : Nat → List Nat → List (List Nat)
  | 0, _ => [[]]
  | _ + 1, [] => []
  | k + 1, x :: rest => (subsets k rest).map (x :: ·) ++ subsets (k + 1) rest

def principal (S : List Nat) : List (List Poly) := S.map (fun i => S.map (fun j => (negJ.getD i []).getD j []))

def charCoeff (k : Nat) : Poly := sumList ((subsets k (List.range 9)).map (fun S => detP k (principal S)))


/-- a sum of polynomials that are all empty is empty (structural, by the definitions of `sumList` and `add`) -/
theorem sumList_map_nil (l : List (List Nat)) (g : List Nat → Poly)
    (h : l.all (fun S => (g S).isEmpty) = true) : sumList (l.map g) = [] := by
  induction l with
  | nil => rfl
  | cons S rest ih =>
    simp only [List.all_cons, Bool.and_eq_true] at h
    have hS : g S = [] := List.isEmpty_iff.mp h.1
    simp only [List.map_cons, sumList, ih h.2, hS]
    rfl

end NineRCert
