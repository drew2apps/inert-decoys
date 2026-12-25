# earlier study `no-hopf-irreversible-lean`: a Lean 4 kernel-checked certificate for "NINE has no Hopf bifurcation" (2026-12-18 UTC)

**Independently checked in `no-hopf-irreversible-lean-and-dead-end` ; check `no-hopf-irreversible-lean-and-dead-end` replacement text
applied . No person has read the Lean files.** Nothing was sent to anyone; nothing was pushed.

## Bottom line

1. **The computational core of NINE result is now checked by the Lean 4 kernel** (Lean 4.24.0 core, no
 Mathlib; 47 stated theorems (58 constants in the axiom audit, 11 of them auto-generated equation lemmas); 0 `sorry`; 0 `native_decide`; axioms `propext` only for all computational theorems, and
 `propext`, `Classical.choice`, `Quot.sound` for the five `grind` algebra theorems). Clean build 273 s (check `no-hopf-irreversible-lean-and-dead-end`: 192 s),
 largest process 3.3 GB (check `no-hopf-irreversible-lean-and-dead-end`: 3.61 GB), on a shared 2-core / 8 GB machine.
2. What the kernel checks, end to end from the reaction list:
 - the characteristic polynomial of NINE's Jacobian (in the 10 steady-state variables of check `irreversible-imaginary-eigenvalue`'s parametrization) is
 `λ^3 (λ^6 + c1 λ^5 + … + c6)` with `c1 … c6` the listed polynomials (principal minors computed in the kernel);
 - `c1`, `Δ2` (296 terms), `P6` (18), `N5` (2), `N6 P5 − N5 P6` (420) have only positive coefficients (exact sparse
 canonical forms);
 - `Δ3`, `Δ4 = H4`, `B2+` and **Vassena's `T` (851,372 terms in flint's expansion)** have only nonnegative
 coefficients and are nonzero, through an exact Kronecker (big-integer) encoding evaluated with GMP in the kernel,
 slice by slice in the exponent of `y12`; every slice is also matched against flint's expansion by a hash mod
 `2^61 − 1`;
 - over any linearly ordered commutative ring (ℤ, ℚ, ℝ, …): the Hurwitz determinants `Δ2 … Δ5` of the 5×5 Hurwitz
 matrix equal Vassena's recursive formulas (4.4); his identity (4.11)
 `P6 Δ5 = (N6 P5 − N5 P6) Δ4 + c6 (T + N5 B2+)` holds; hence `Δ5 > 0` whenever `P6, N6 P5 − N5 P6, Δ4, c6, T, N5,
 B2+ > 0`.
3. **Not in Lean** (stated precisely below): that these sparse-list computations are polynomial arithmetic, the
 Kronecker decoding lemma, "positive coefficients ⇒ positive at positive points", the Routh–Hurwitz criterion and
 the Lemma 5.7 step (an imaginary pair forces Δ5 = 0 and c6 = Δ4ω²/Δ3 > 0), and the steady-state parametrization of
 NINE (`checks/irreversible-imaginary-eigenvalue/check` `irreversible-positivity`'s `e1 = b10 s, e4 = b4 s, f7 = b4 r, f10 = b10 r` on the face `u2 = v5 = x8 = y11 = 0`).
4. Feasibility finding: the plain sparse approach (sorted-list multiplication in the kernel) costs about 30 s for Δ3
 (6,668 terms); T (about 10 million term products) would take hours. A single Kronecker integer for T (≈ 76 MB)
 ran out of memory (> 6 GB). Slicing by the exponent of `y12` (six integers of ≈ 12.7 MB per polynomial, each slice
 its own theorem) brought T down to 6 theorems of about 25 s and 2.7 GB each. No factorization of T was needed.

## What each Lean theorem says, in plain mathematics

Variables: `a, b4, b10, c, s, r, u3, v6, x9, y12` (check `irreversible-imaginary-eigenvalue`'s variables on NINE's steady-state set; `s, r` occupy the
slots of `e1, f7`). A `Poly` is a list of (packed exponent vector, integer coefficient); `wf` = keys strictly
decreasing, no zero coefficient, every exponent `< 16`.

| file | theorems | statement |
|---|---|---|
| `CharPoly.lean` | `charCoeff_1 … charCoeff_9` | Build `J` from NINE's 8 reactions (A+E→U, U→B+E, B+E→V, V→C+E, C+F→X, X→B+F, B+F→Y, Y→A+F) with the listed rate derivatives; `charCoeff k` = sum of the k×k principal minors of `−J` (Laplace expansion in sparse arithmetic). Then `charCoeff k = c_k` (k = 1..6, the lists in `Data.lean`) and `charCoeff 7 = charCoeff 8 = charCoeff 9 = 0`. |
| `Cert.lean` | `inputs_ok` | `c1..c6, P5, P6` are canonical; each is homogeneous of degree `k` (5 for P5, 6 for P6) in the grading `w` = total degree in `a, b4, b10, c, u3, v6, x9, y12` (not `s, r`); exponents ≤ 1 except `b4, b10` ≤ 2. |
| `Cert.lean` | `tBound_lt` | The triangle-inequality (L1) bound on the coefficients of T, computed from the L1 norms of the inputs along T's defining formula, is `< 2^32`. It also dominates the bounds for Δ3, Δ4, B2+ (sub-sums of the same terms). |
| `Cert.lean` | `N5_pos, P6_pos, X_pos, D2_pos` | `N5 := P5 − c5` (2 terms), `P6` (18), `X := N6 P5 − N5 P6` with `N6 := P6 − c6` (420), `Δ2 := c1 c2 − c3` (296): canonical, all coefficients positive. |
| `Delta1.lean` | `c1_pos` | `c1` (12 terms): all coefficients positive. |
| `Cert.lean` | `sD3_j, sD4_j, sB2_j, sT_j`, `*_len` | For Q ∈ {Δ3, Δ4, B2+, T}, built from `c_k, P5, P6` by Vassena's formulas (c0 = 1), and each `j`: the integer `E_j(Q)` = Q's `y12^j`-slice evaluated at `b4 = 1` and `v = 2^(33·W_v)` (mixed radix: `a` 1, `b10` 6, `c` 66, `s` 396, `r` 2376, `u3` 14256, `v6` 85536, `x9` 513216; 3,079,296 slots) satisfies `0 ≤ E_j < 2^(33·3079296)`, every 33-bit digit `< 2^32`, and `E_j mod (2^61−1)` = flint's value (nonzero). Slice counts: 4, 5, 5, 6. |
| `Algebra.lean` | `hur_det2..5`, `ident_411`, `pos_step`, `delta5_pos` | Over any commutative ring: `det(Hurwitz_k) = Δk` formulas (4.4); identity (4.11). Over any linearly ordered commutative ring: `0 < P6, 0 < N6P5 − N5P6, 0 < det Hur4, 0 < c6, 0 < T, 0 < N5, 0 < B2+ ⇒ 0 < det Hur5` (with `c5 = P5 − N5, c6 = P6 − N6`). |

The integers `E_j(Q)` are computed in the kernel *from the encodings of the inputs*, using only `Int` `+, −, ×`
(evaluation at a point is a ring homomorphism, so this equals the encoding of Q itself). T is never expanded
term by term in Lean; the hash match ties the Lean value to flint's 851,372-term expansion (`checks/irreversible-imaginary-eigenvalue/check` `irreversible-positivity`).

## The argument outside Lean (what a reader must check by hand)

1. **Sparse arithmetic.** `add` is a merge of key-sorted lists and `mul` sums one shifted, scaled copy of one factor
 per term of the other; on `wf` inputs with exponents `< 16` (checked) the key sum adds exponent vectors without
 carry. Standard; not proved in Lean. (Bug found and fixed while building: a zero stoichiometric coefficient
 produced a zero term; the kernel refused `charCoeff 4 = c4` until it was filtered. The final checks compare
 with `wf` lists, so zero terms cannot hide.)
2. **Kronecker decoding lemma.** Let Q be homogeneous of `w`-degree d with deg ≤ 5 in each of `a, c, s, r, u3, v6,
 x9, y12`, ≤ 10 in `b10`, and all coefficients of absolute value `< 2^32`. Within a `y12`-slice, the `b4` exponent
 is `d −` (the other w-degrees), so `m ↦ idx(m)` is injective on monomials with these bounds, with `idx < 3,079,296`.
 Hence `E_j = Σ q_m 2^(33·idx(m))` is the balanced base-`2^33` expansion with digits `q_m ∈ (−2^32, 2^32)`, which is
 unique; if `E_j ≥ 0` has all standard digits `< 2^32`, the two expansions coincide and every `q_m ≥ 0`. The bounds
 hold: Δ3, Δ4, B2+, T are integer combinations of products of at most 5 inputs (read off the formulas), inputs have
 exponent ≤ 1 (`b10` ≤ 2) and are `w`-homogeneous (`inputs_ok`), so Q is `w`-homogeneous (degrees 6, 10, 10, 15) with
 the stated degree bounds; coefficients by `tBound_lt`. A nonzero hash makes every slice nonzero.
 Homogeneity and the degree box of Δ3, Δ4, B2+, T, and `l1 c3, l1 P6 ≥ 1` (needed for the bound to dominate Δ3,
 Δ4, B2+), are read off the formulas by hand (check `no-hopf-irreversible-lean-and-dead-end` re-checked), not kernel-checked; dropping any one side condition
 admits polynomials with negative coefficients that pass the digit test (check `no-hopf-irreversible-lean-and-dead-end` `CheckCounter.lean`). Trust base, for
 the record: the Lean kernel including its GMP-accelerated `Nat` operations, which `decide +kernel` relies on.
3. **Positivity at positive points.** A nonzero polynomial with nonnegative coefficients is `> 0` at every point with
 all variables `> 0`.
4. **NINE's steady states.** Every positive steady state of NINE, for any positive rate constants and totals, gives
 positive values of the 10 variables at which the Jacobian is `J` (Vassena's symbols are the partial derivatives of
 the mass-action rates; on NINE `e1 = b10 s` etc. is check `irreversible-imaginary-eigenvalue`'s parametrization, reproduced by check `irreversible-positivity` with a second
 parametrization). This is material (written proof/D), not re-derived here. The reduced polynomial is
 `det(λI − J)/λ^3` (three conservation laws; `charCoeff_7..9`), whose roots are the eigenvalues on the
 stoichiometric subspace.
5. **From Hurwitz data to "no imaginary pair".** Suppose a positive steady state had eigenvalues ±iω, ω > 0. Then
 (Lemma 5.7 algebra, checked symbolically by check `irreversible-imaginary-eigenvalue`, check `irreversible-positivity`, check `no-hopf-irreversible-lean-and-dead-end`) Δ5 = 0, Δ3ω² = c5Δ2 − c1²c6 and Δ2Δ5 = Δ3Δ4ω² − c6Δ3²,
 so c6 = Δ4ω²/Δ3 > 0, because Δ3, Δ4 > 0 (kernel-checked coefficients, positive point). With c6 > 0 the kernel-checked
 `delta5_pos` gives Δ5 > 0: contradiction. Hence no positive steady state of NINE has a nonzero purely imaginary
 eigenvalue, whatever the sign of c6 (c6 < 0 states exist; they have a real positive eigenvalue). The Lemma 5.7
 step, Orlando's formula and "positive coefficients ⇒ positive value" are not in Lean. ( text said "c6 < 0
 gives a real positive eigenvalue … so no imaginary pair"; that does not follow, check `no-hopf-irreversible-lean-and-dead-end` C9; replaced.)
6. **Two copies of the formulas.** `sD3/sD4/sB2/sT` in `Cert.lean` and `D3f/D4f/B2f/Tf` in `Algebra.lean` write the
 same formulas twice (once on slice lists, once in a ring); they are not linked by a Lean theorem. Read them side by
 side (both match `checks/irreversible-imaginary-eigenvalue/r18_T_nine.py`).

`P5, P6` need no justification: identity (4.11) holds for any split `c5 = P5 − N5`, `c6 = P6 − N6`, so they are
certificate data (taken from Vassena's (4.3) split, restricted to NINE).

## Timings (clean `lake build`, Lean 4.24.0, 2 cores shared with other studies)

Final clean build (`build.log`, via `run_timed.py`): **273 s wall**, exit 0, largest single process 3.3 GB;
`CharPoly` 161 s and `Cert` 259 s ran in parallel (lake's default), the rest under 11 s. Measured during development: `Cert.lean` 170 s clean (290 s under load),
peak RSS 3.0 GB; per T-slice about 25 s / 2.7 GB; `CharPoly.lean` 102 s, peak 3.5 GB (c6: 23 s); `Algebra.lean`
10–18 s; the rest < 1 s. `Forge.lean` 26 s. Dead ends measured: sparse Δ2+Δ3 35 s; unsliced Kronecker Δ4 37 s /
4.4 GB, unsliced T killed at 6.1 GB; kernel `Nat.pow` with exponent ≥ 2^24 falls off GMP (fixed by `pow2`).

## Forged negatives (`lean/Forge.lean`, all refused as stated; `forge.log`)

−Δ2 and c5 refused by `allPos`; X with one term dropped refused; `c5`, `c6` (which have negative coefficients)
refused by the Kronecker digit check; −(Δ3 slice), Δ3 slice − 1 (borrow) and a −1 planted in a middle slot refused;
a wrong hash and swapped slices refused; `inputOk 2 c1` refused; a reversed list refused by `wf`; the L1 bound does
not fit 30 bits. Sanity flips (`lean/forge_flips/`): `Flip1.lean` (`allPos c5 = true`) is rejected with
"decide proved that the proposition … is false"; `Flip2.lean` (a forged Kronecker slice `= true`) is not accepted. In the elaborator aborted with a
stack overflow (exit 134; check `no-hopf-irreversible-lean-and-dead-end` saw this with and without `--tstack=4000000`). : the forged value now sits
behind a name (`flip2Val`) and `forge_flips/run_flips.sh` runs both flips with `ulimit -s unlimited` and
`--tstack=4000000`; both now exit 1 (`flips.log`). Lean cannot print the explanation of the failure (heartbeat
limit in the message printer), so Forge F7 (`digitsNonneg0 (sD3₀ − 1) = false`, kernel-proved) remains the real
negative control for this check.

## Axioms (`axioms_audit.txt`, enumerated from the environment by `lean/Audit.lean`)

58 constants (47 stated theorems + 11 equation lemmas). Computational theorems: `propext` (from `decide`'s Bool reflection) or none. `grind` theorems
(`hur_det2..5`, `ident_411`, `pos_step`, `delta5_pos`): `propext, Classical.choice, Quot.sound`. No `sorryAx`, no
`Lean.ofReduceBool` (no `native_decide`).

## Reproduce

```
python3 -I checks/irreversible-imaginary-eigenvalue/r18_core.py # writes r18_c.pkl (~10 s; sha256 used here 9488b1b2…d1dd55)
python3 -I results/no-hopf-irreversible-lean/gen_nine_cert.py r18_c.pkl # regenerates lean/NineCert/Data.lean, Hashes.lean (byte-identical, gen.log)
cd results/no-hopf-irreversible-lean/lean && lake build && lake env lean Audit.lean && lake env lean Forge.lean && ./forge_flips/run_flips.sh
```
(run the generator from `results/no-hopf-irreversible-lean/`; toolchain `leanprover/lean4:v4.24.0`; `run_timed.py` wraps a command and prints exit code, seconds and peak RSS).

## What remains

- Formalize the bridge (sparse lists ↔ polynomials, Kronecker decoding, positivity at positive points) — would need
 Mathlib's `MvPolynomial` or a hand-rolled evaluation semantics with `grind`; the evaluation-homomorphism property
 of `enc` and the balanced-digit lemma are the two real lemmas.
- Routh–Hurwitz / CFM Prop. 1 in Lean (Mathlib has no Routh–Hurwitz theorem as far as we know; not checked).
- The steady-state parametrization of NINE (`checks/irreversible-imaginary-eigenvalue/check` `irreversible-positivity`) in Lean: show that every positive steady state yields positive
 `a, …, y12` with Jacobian `J`.
- Link `Cert.lean`'s slice formulas to `Algebra.lean`'s ring formulas by one theorem.
- Human review of everything above.
