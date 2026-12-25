import NineRCert.SPoly
import NineRCert.Kron
import NineRCert.Data
/-!
# NINE_R: positivity of the small inputs, by exact sparse arithmetic in the kernel

All proofs are `decide +kernel` (no `native_decide`, no `sorry`).
Variables (key bits): a 0, b4 5, b10 10, c 15, s 20, r 25, u3 30, v6 35, x9 40, y12 45, R1 50, R2 55, R3 60, R4 65.
-/
set_option Elab.async false
set_option maxRecDepth 100000
namespace NineRCert

/-- w-degree: total exponent in a, b4, b10, c, u3, v6, x9, y12 (not s, r, R1..R4) -/
def wdeg (key : Nat) : Nat :=
  field key 0 + field key 1 + field key 2 + field key 3 + field key 6 + field key 7 + field key 8 + field key 9

/-- canonical, homogeneous of w-degree `d`, exponents ≤ 1 except b4, b10, R2, R4 ≤ 2 -/
def inputOk (d : Nat) (p : Poly) : Bool :=
  wf p && p.all (fun t =>
    Nat.beq (wdeg t.1) d &&
    (List.range 14).all (fun i => Nat.ble (field t.1 i) (if i == 1 || i == 2 || i == 11 || i == 13 then 2 else 1)))

/-- some term has exponent 0 in R1..R4 (needed for the faces where some binding steps are irreversible) -/
def hasRfree (p : Poly) : Bool := p.any (fun t => Nat.beq (t.1 >>> 50) 0)

def posOk (p : Poly) (n : Nat) : Bool := wf p && allPos p && hasRfree p && p.length == n

theorem inputs_ok : (inputOk 1 c1 && inputOk 2 c2 && inputOk 3 c3 && inputOk 4 c4 && inputOk 5 c5 && inputOk 6 c6 &&
    inputOk 5 P5 && inputOk 6 P6) = true := by decide +kernel

def N5 : Poly := sub P5 c5
def N6 : Poly := sub P6 c6
def X : Poly := sub (mul N6 P5) (mul N5 P6)
def D2 : Poly := sub (mul c1 c2) c3

theorem c1_pos : posOk c1 20 = true := by decide +kernel
theorem c2_pos : posOk c2 140 = true := by decide +kernel
theorem c3_pos : posOk c3 438 = true := by decide +kernel
theorem c4_pos : posOk c4 629 = true := by decide +kernel
theorem P5_pos : posOk P5 372 = true := by decide +kernel
theorem P6_pos : posOk P6 58 = true := by decide +kernel
theorem N5_pos : posOk N5 4 = true := by decide +kernel
theorem N6_pos : posOk N6 24 = true := by decide +kernel
theorem X_pos : posOk X 4812 = true := by decide +kernel
theorem D2_pos : posOk D2 1266 = true := by decide +kernel

end NineRCert
