import NineRCert.Kron
import NineRCert.Data
import NineRCert.HashD3
/-!
# NINE_R: Δ3 = c3 Δ2 − c1² c4 + c1 c5 has only nonnegative coefficients (two-level Kronecker, kernel GMP)

All proofs `decide +kernel`.

Outer variables y12, R1, R2, R3, R4 (kept in their key fields); inner variables a, b10, c, s, r, u3, v6, x9 with
mixed radices 4, 7, 4, 4, 4, 4, 4, 4 (114,688 slots), `b4` dropped (w-homogeneity), 22 bits per slot. The inputs
`c1 … c5` of `Data.lean` are grouped by outer key (`groupS`); Δ3 is then formed with `SPoly`'s sorted-merge
`add`/`sub`/`mul` on outer keys, whose coefficients are now the inner big integers (multiplied by the kernel with
GMP). The result is the canonical two-level form of Δ3: every outer key that occurs, once, with its inner integer.
`D3_nonneg` checks every inner integer: all base-2^22 digits `< 2^21`; and the list of (outer key, inner integer
mod 2^61 − 1) equals flint's (`HashD3.lean`, 519 outer keys), which ties the kernel's Δ3 to flint's 88,721-term
expansion and shows that it is nonzero.
-/
set_option Elab.async false
set_option maxRecDepth 100000
namespace NineRCert

def KB3 : Nat := 22
/-- key fields of y12, R1, R2, R3, R4 -/
def vmask : Nat := (31 <<< 45) + (31 <<< 50) + (31 <<< 55) + (31 <<< 60) + (31 <<< 65)
/-- inner mixed-radix weights: a 1, b10 4, c 28, s 112, r 448, u3 1792, v6 7168, x9 28672; others 0 -/
def w3 : List Nat := [1, 0, 4, 28, 112, 448, 1792, 7168, 28672, 0, 0, 0, 0, 0]
def slots3 : Nat := 114688

def g3 : Poly → Poly := groupS KB3 vmask w3

def D3full : Poly :=
  let e1 := g3 c1; let e2 := g3 c2; let e3 := g3 c3; let e4 := g3 c4; let e5 := g3 c5
  let d2 := sub (mul e1 e2) e3
  add (sub (mul e3 d2) (mul (mul e1 e1) e4)) (mul e1 e5)

/-- L1 bound on Δ3's coefficients along its defining formula: `< 2^21` -/
def d3Bound : Nat :=
  let a1 := l1 c1; let a2 := l1 c2; let a3 := l1 c3; let a4 := l1 c4; let a5 := l1 c5
  a3 * (a1 * a2 + a3) + a1 * a1 * a4 + a1 * a5
theorem d3Bound_lt : Nat.blt d3Bound (2 ^ 21) = true := by decide +kernel

theorem D3_nonneg : (D3full.all (fun t => digitsNonneg0 t.2 KB3 slots3) &&
    D3full.map (fun t => (t.1, t.2.toNat % PR)) == keyHashD3) = true := by decide +kernel

/-- the outer key 0 (y12 = R1 = R2 = R3 = R4 = 0) carries a nonzero inner integer: Δ3 has a positive coefficient
free of R1..R4 -/
theorem D3_Rfree : (keyHashD3.getLast?.map (fun t => t.1 == 0 && t.2 != 0)) = some true := by decide +kernel

end NineRCert
