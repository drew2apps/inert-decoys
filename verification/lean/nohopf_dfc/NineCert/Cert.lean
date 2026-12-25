import NineCert.SPoly
import NineCert.Data
import NineCert.Kron
import NineCert.Hashes
/-!
# NINE: kernel-checked positivity certificate for Vassena's T and the inputs of identity (4.11)

All proofs are `decide +kernel` (no `native_decide`, no `sorry`).
See `results/no-hopf-irreversible-lean/REPORT.md` for the plain-mathematics statement and for what is outside Lean.
-/
set_option Elab.async false
set_option maxRecDepth 100000
namespace NineCert

/-! ## Input side conditions -/

/-- every input is canonical, homogeneous of w-degree k (w = total degree in a, b4, b10, c, u3, v6, x9, y12), and
has exponent ≤ 1 in every variable except b4, b10 (≤ 2) -/
theorem inputs_ok : (inputOk 1 c1 && inputOk 2 c2 && inputOk 3 c3 && inputOk 4 c4 && inputOk 5 c5 && inputOk 6 c6 &&
    inputOk 5 P5 && inputOk 6 P6) = true := by decide +kernel

/-- L1-norm (triangle-inequality) bound on every coefficient of T as given by its defining formula -/
def tBound : Nat :=
  let a1 := l1 c1; let a2 := l1 c2; let a3 := l1 c3; let a4 := l1 c4; let a5 := l1 c5; let a6 := l1 c6
  let p5 := l1 P5; let p6 := l1 P6; let n5 := p5 + a5
  let d2 := a1 * a2 + a3
  let d3 := a3 * d2 + a1 * a1 * a4 + a1 * a5
  let d4 := a4 * (d3 + a1 * a5) + a5 * (a2 * d2 + 2 * a1 * a4) + a5 * a5 + a1 * a6 * d2
  let b1 := a3 * d3 + a1 * a5 * d2 + a1 * a1 * a1 * a6
  let b2 := p5 * (a2 * d2 + 2 * a1 * a4 + p5 + a5) + a1 * p6 * (a1 * a2 + 2 * a3)
  p5 * d4 + p6 * b1 + n5 * b2

/-- the same bound dominates those of Δ3, Δ4, B2+ (each is a sub-sum of the bound's terms, all inputs having L1 ≥ 1);
it is below 2^(K-1) = 2^32 -/
theorem tBound_lt : (Nat.blt tBound (2 ^ (K - 1)) && Nat.ble 1 (l1 c1) && Nat.ble 1 (l1 P5)) = true := by decide +kernel

/-! ## Small polynomials, by sparse arithmetic (exact canonical forms) -/

def N5 : Poly := sub P5 c5
def N6 : Poly := sub P6 c6
def X : Poly := sub (mul N6 P5) (mul N5 P6)
def D2 : Poly := sub (mul c1 c2) c3

theorem N5_pos : (wf N5 && allPos N5 && N5.length == 2) = true := by decide +kernel
theorem P6_pos : (wf P6 && allPos P6 && P6.length == 18) = true := by decide +kernel
theorem X_pos : (wf X && allPos X && X.length == 420) = true := by decide +kernel
theorem D2_pos : (wf D2 && allPos D2 && D2.length == 296) = true := by decide +kernel

/-! ## Large polynomials, y12-slice by y12-slice, by Kronecker encoding (GMP) -/

def PR : Nat := 2 ^ 61 - 1

/-- slice check: all base-2^K digits nonnegative, and the value mod 2^61-1 equals flint's -/
def sliceOk (x : Int) (h : Nat) : Bool := digitsNonneg0 x slots8 && Nat.beq (x.toNat % PR) h && !Nat.beq h 0

def sD3 : List Int :=
  let e1 := slices c1; let e2 := slices c2; let e3 := slices c3; let e4 := slices c4; let e5 := slices c5
  let d2 := subS (mulS e1 e2) e3
  addS (subS (mulS e3 d2) (mulS (mulS e1 e1) e4)) (mulS e1 e5)

def sD4 : List Int :=
  let e1 := slices c1; let e2 := slices c2; let e3 := slices c3; let e4 := slices c4; let e5 := slices c5
  let e6 := slices c6
  let d2 := subS (mulS e1 e2) e3
  let d3 := addS (subS (mulS e3 d2) (mulS (mulS e1 e1) e4)) (mulS e1 e5)
  addS (subS (subS (mulS e4 (subS d3 (mulS e1 e5))) (mulS e5 (subS (mulS e2 d2) (smulS 2 (mulS e1 e4)))))
    (mulS e5 e5)) (mulS (mulS e1 e6) d2)

def sB2 : List Int :=
  let e1 := slices c1; let e2 := slices c2; let e3 := slices c3; let e4 := slices c4; let e5 := slices c5
  let p5 := slices P5; let p6 := slices P6
  let d2 := subS (mulS e1 e2) e3
  subS (mulS p5 (addS (addS (subS (mulS e2 d2) (smulS 2 (mulS e1 e4))) p5) e5))
    (mulS (mulS e1 p6) (subS (mulS e1 e2) (smulS 2 e3)))

/-- Vassena's T = P5 Δ4 − P6 B1+ − N5 B2+ (Lemma 4.4), with c0 = 1 -/
def sT : List Int :=
  let e1 := slices c1; let e2 := slices c2; let e3 := slices c3; let e4 := slices c4; let e5 := slices c5
  let e6 := slices c6; let p5 := slices P5; let p6 := slices P6; let n5 := subS p5 e5
  let d2 := subS (mulS e1 e2) e3
  let d3 := addS (subS (mulS e3 d2) (mulS (mulS e1 e1) e4)) (mulS e1 e5)
  let d4 := addS (subS (subS (mulS e4 (subS d3 (mulS e1 e5))) (mulS e5 (subS (mulS e2 d2) (smulS 2 (mulS e1 e4)))))
    (mulS e5 e5)) (mulS (mulS e1 e6) d2)
  let b1 := addS (subS (mulS e3 d3) (mulS (mulS e1 e5) d2)) (mulS (mulS (mulS e1 e1) e1) e6)
  let b2 := subS (mulS p5 (addS (addS (subS (mulS e2 d2) (smulS 2 (mulS e1 e4))) p5) e5))
    (mulS (mulS e1 p6) (subS (mulS e1 e2) (smulS 2 e3)))
  subS (subS (mulS p5 d4) (mulS p6 b1)) (mulS n5 b2)

theorem sD3_len : (sD3.length == 4 && hashD3.length == 4) = true := by decide +kernel
theorem sD4_len : (sD4.length == 5 && hashD4.length == 5) = true := by decide +kernel
theorem sB2_len : (sB2.length == 5 && hashB2.length == 5) = true := by decide +kernel
theorem sT_len : (sT.length == 6 && hashT.length == 6) = true := by decide +kernel
theorem sD3_0 : sliceOk (sD3.getD 0 0) (hashD3.getD 0 0) = true := by decide +kernel
theorem sD3_1 : sliceOk (sD3.getD 1 0) (hashD3.getD 1 0) = true := by decide +kernel
theorem sD3_2 : sliceOk (sD3.getD 2 0) (hashD3.getD 2 0) = true := by decide +kernel
theorem sD3_3 : sliceOk (sD3.getD 3 0) (hashD3.getD 3 0) = true := by decide +kernel
theorem sD4_0 : sliceOk (sD4.getD 0 0) (hashD4.getD 0 0) = true := by decide +kernel
theorem sD4_1 : sliceOk (sD4.getD 1 0) (hashD4.getD 1 0) = true := by decide +kernel
theorem sD4_2 : sliceOk (sD4.getD 2 0) (hashD4.getD 2 0) = true := by decide +kernel
theorem sD4_3 : sliceOk (sD4.getD 3 0) (hashD4.getD 3 0) = true := by decide +kernel
theorem sD4_4 : sliceOk (sD4.getD 4 0) (hashD4.getD 4 0) = true := by decide +kernel
theorem sB2_0 : sliceOk (sB2.getD 0 0) (hashB2.getD 0 0) = true := by decide +kernel
theorem sB2_1 : sliceOk (sB2.getD 1 0) (hashB2.getD 1 0) = true := by decide +kernel
theorem sB2_2 : sliceOk (sB2.getD 2 0) (hashB2.getD 2 0) = true := by decide +kernel
theorem sB2_3 : sliceOk (sB2.getD 3 0) (hashB2.getD 3 0) = true := by decide +kernel
theorem sB2_4 : sliceOk (sB2.getD 4 0) (hashB2.getD 4 0) = true := by decide +kernel
theorem sT_0 : sliceOk (sT.getD 0 0) (hashT.getD 0 0) = true := by decide +kernel
theorem sT_1 : sliceOk (sT.getD 1 0) (hashT.getD 1 0) = true := by decide +kernel
theorem sT_2 : sliceOk (sT.getD 2 0) (hashT.getD 2 0) = true := by decide +kernel
theorem sT_3 : sliceOk (sT.getD 3 0) (hashT.getD 3 0) = true := by decide +kernel
theorem sT_4 : sliceOk (sT.getD 4 0) (hashT.getD 4 0) = true := by decide +kernel
theorem sT_5 : sliceOk (sT.getD 5 0) (hashT.getD 5 0) = true := by decide +kernel

end NineCert
