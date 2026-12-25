import NineCert.SPoly
import NineCert.Data
/-!
# NINE's Jacobian and its characteristic polynomial, computed in the kernel



Species order A, B, C, E, F, U, V, X, Y (indices 0..8). NINE (irreversible binding) has the eight reactions below.
For each reaction we list its reactants with the partial derivative of its rate with respect to that reactant,
written in the 10 variables a, b4, b10, c, s, r, u3, v6, x9, y12 (key bits as in `Data.lean`):
Vassena's symbols with NINE's steady-state relations e1 = b10 s, e4 = b4 s, f7 = b4 r, f10 = b10 r substituted
(check `irreversible-imaginary-eigenvalue`'s parametrization; see REPORT.md). The Jacobian is `J[t][j] = Σ_reactions ν_t · ∂rate/∂x_j`.

`charCoeff k` is the sum of the k×k principal minors of `−J`, i.e. the coefficient of λ^(9−k) in det(λI − J).
The theorems check `charCoeff k = c_k` (k = 1..6, the inputs of `Data.lean`) and `charCoeff k = 0` (k = 7, 8, 9).
-/
set_option Elab.async false
set_option maxRecDepth 100000
namespace NineCert

def v (i : Nat) : Poly := [(1 <<< (5 * i), 1)]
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

/-- (reactants, products, [(reactant, ∂rate/∂reactant)]) -/
def rxns : List (List Nat × List Nat × List (Nat × Poly)) :=
  [ ([0, 3], [5], [(0, a_), (3, mul b10_ s_)]),      -- A + E → U (∂/∂A = a, ∂/∂E = e1 = b10 s)
    ([5], [1, 3], [(5, u3_)]),                       -- U → B + E (u3)
    ([1, 3], [6], [(1, b4_), (3, mul b4_ s_)]),      -- B + E → V (b4, e4 = b4 s)
    ([6], [2, 3], [(6, v6_)]),                       -- V → C + E (v6)
    ([2, 4], [7], [(2, c_), (4, mul b4_ r_)]),       -- C + F → X (c, f7 = b4 r)
    ([7], [1, 4], [(7, x9_)]),                       -- X → B + F (x9)
    ([1, 4], [8], [(1, b10_), (4, mul b10_ r_)]),    -- B + F → Y (b10, f10 = b10 r)
    ([8], [0, 4], [(8, y12_)]) ]                     -- Y → A + F (y12)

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


/-! ## The inputs `c1 … c6` of `Data.lean` are the char-poly coefficients of NINE's Jacobian -/
theorem charCoeff_1 : charCoeff 1 = c1 := by decide +kernel
theorem charCoeff_2 : charCoeff 2 = c2 := by decide +kernel
theorem charCoeff_3 : charCoeff 3 = c3 := by decide +kernel
theorem charCoeff_4 : charCoeff 4 = c4 := by decide +kernel
theorem charCoeff_5 : charCoeff 5 = c5 := by decide +kernel
theorem charCoeff_6 : charCoeff 6 = c6 := by decide +kernel
/-- three conservation laws: the λ^2, λ^1, λ^0 coefficients vanish, so det(λI − J) = λ^3 (λ^6 + c1 λ^5 + … + c6) -/
theorem charCoeff_7 : charCoeff 7 = [] := by decide +kernel
theorem charCoeff_8 : charCoeff 8 = [] := by decide +kernel
theorem charCoeff_9 : charCoeff 9 = [] := by decide +kernel

end NineCert
