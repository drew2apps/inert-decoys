# earlier study `no-hopf-reversible-lean-partial`: Lean 4 kernel certificate for NINE_R (partial)

**Draft, unreviewed. No person
has read the Lean files.** Nothing was sent to anyone; nothing was pushed. status: A = kernel-checked Lean,
D = computed (exact, outside Lean).

## Bottom line

1. **Kernel-checked (kernel-checked, scope below):** for NINE_R in earlier study `no-hopf-reversible-certificate`'s 14-variable chart of the positive
 steady-state set,
 - the characteristic polynomial of the Jacobian, computed in the kernel from the **12 reactions**, is
 `λ^3 (λ^6 + c1 λ^5 + … + c6)` with `c1 … c6` the generated inputs (all nine coefficients checked; the λ^2, λ^1,
 λ^0 coefficients are 0);
 - `c1, c2, c3, c4, P5, P6, N5, N6, X = N6 P5 − N5 P6` (4,812 terms) and **Δ2** (1,266 terms) have only positive
 coefficients, each with a term free of R1..R4 (exact sparse canonical forms);
 - **Δ3** (88,721 terms) has only nonnegative coefficients and a positive coefficient free of R1..R4, by a new
 two-level Kronecker encoding (outer keys y12, R1..R4; inner big integers), matched against flint's expansion
 key by key (519 outer keys, values mod 2^61 − 1).
2. **Not kernel-checked: Δ4 (3,961,080 terms), B2+ (1,851,346) and T (79,847,380 terms, with the 666-square
 certificate).** So the NINE_R no-Hopf result is **not** proved in Lean. It rests, as before, on earlier study `no-hopf-reversible-certificate`'s
 exact computation (computed) plus the written argument (written proof), both unreviewed except for check `no-hopf-reversible-certificate`.
3. Feasibility finding (measured, below): with the encodings available here, the kernel needs roughly
 25 bytes of memory per byte of encoded output. Δ4's encoding is at least about 2 GB under every split we
 measured, because the polynomial fills under 1% of any radix box (waste ≥ 130×). That means tens of GB for Δ4, and T is
 about 20 times larger again. This is out of reach on this 2-core / 8 GB machine, and probably on the Mac too
 (see "Plan for the rest").

Clean sequential build: **325 s wall**, exit 0, largest process **5.7 GB** (CharPoly6), 41 theorems (39 stated +
2 equation lemmas), **0 `sorry`, 0 `native_decide`**. Axioms: none or `propext` for every computational theorem;
`propext, Quot.sound` for the four list-lemma theorems (`minors7_all`, `minors8_all`, `charCoeff_7`, `charCoeff_8`).
No `Classical.choice`, no `sorryAx`, no `Lean.ofReduceBool` (`axioms_audit.txt`, enumerated from the environment).

## Files (`results/no-hopf-reversible-lean-partial/`)

| file | role |
|---|---|
| `gen_niner_cert.py` | untrusted generator: study `no-hopf-reversible-certificate`'s `nhr_core.py` → `lean/NineRCert/Data.lean` (c1..c6, P5, P6 in the chart). Byte-identical on rerun (sha256 `2d706604…e61468`, `gen.log`) |
| `gen_hashes.py` | untrusted generator: flint's Δ3 → `lean/NineRCert/HashD3.lean` (sorted list of (outer key, value mod 2^61−1)) |
| `lean/NineRCert/SPoly.lean` | study `stable-core-firing`'s sparse arithmetic, widened to 14 variables (70-bit keys) |
| `lean/NineRCert/Kron.lean` | two-level encoding: `group`/`groupS` (outer key → inner integer via study `stable-core-firing`'s balanced `encTree`), `digitsNonneg0`, helpers |
| `lean/NineRCert/Small.lean` | `inputs_ok`, `c1_pos … c4_pos`, `P5_pos`, `P6_pos`, `N5_pos`, `N6_pos`, `X_pos`, `D2_pos` |
| `lean/NineRCert/CharPoly*.lean` | Jacobian from the 12 reactions; `charCoeff_1 … charCoeff_9`; 7×7 and 8×8 minors in chunk files (memory), joined by list lemmas |
| `lean/NineRCert/Delta3.lean` | `d3Bound_lt`, `D3_nonneg`, `D3_Rfree` |
| `lean/Forge.lean`, `lean/forge_flips/Flip1.lean` | 14 forged inputs refused; one sanity flip |
| `lean/Audit.lean`, `axioms_audit.txt` | axiom audit over every theorem in the environment |
| `lean/build_seq.sh`, `build.log` | sequential build with per-module time and peak RSS |
| `split.py`, `split2.py`, `cost.py`, `grade.py`, `tdeg.py`, `search.py` | cost-model scripts (measurements quoted below; `search.py` was stopped, too slow) |

## What each theorem says, in plain mathematics

Variables, in key order: `a, b4, b10, c, s, r, u3, v6, x9, y12, R1, R2, R3, R4`. They are study `no-hopf-reversible-certificate`'s chart:
`u2 = R1 u3, v5 = R2 v6, x8 = R3 x9, y11 = R4 y12, e1 = b10 (1+R1) s, e4 = b4 (1+R4) s, f10 = b10 (1+R2) r,
f7 = b4 (1+R3) r`. A `Poly` is a list of (packed exponent vector, integer); `wf` means keys strictly decreasing,
no zero coefficient and every exponent `< 16`.

- `charCoeff_k` (k = 1..6): build the 9×9 Jacobian `J[t][j] = Σ_reactions ν_t ∂rate/∂x_j` from NINE_R's 12
 reactions (A+E⇌U→B+E, B+E⇌V→C+E, C+F⇌X→B+F, B+F⇌Y→A+F) with the partial derivatives written in the chart. Then
 the sum of the k×k principal minors of `−J` (Laplace expansion in exact sparse arithmetic) equals the input
 `c_k`. `charCoeff_7/8/9`: those sums are the empty polynomial (0). For 7 and 8 this is proved by checking that
 every principal minor is 0, in chunks of 6 (or 3) subsets per file, joined by `minors_split` / `sumList_map_nil`.
- `inputs_ok`: `c1..c6, P5, P6` are canonical. Each is homogeneous of w-degree k (5 for P5, 6 for P6), where the
 w-degree is the total degree in `a, b4, b10, c, u3, v6, x9, y12`. Exponents are ≤ 1 except `b4, b10, R2, R4` ≤ 2.
- `*_pos`: the listed polynomial, computed in the kernel (`N5 = P5 − c5`, `N6 = P6 − c6`, `X = N6 P5 − N5 P6`,
 `Δ2 = c1 c2 − c3`), is canonical, has exactly the stated number of terms, all coefficients positive, and a term
 with no R1..R4.
- `d3Bound_lt`: the triangle-inequality bound on Δ3's coefficients, read off its formula, is `< 2^21`.
- `D3_nonneg`: Δ3 `= c3 Δ2 − c1² c4 + c1 c5` is formed in two-level form. The outer key holds the exponents of
 y12, R1..R4. The inner value is the inner polynomial evaluated at `b4 = 1` and
 `v = 2^(22·W_v)` (a 1, b10 4, c 28, s 112, r 448, u3 1792, v6 7168, x9 28672; 114,688 slots). It uses `SPoly`'s
 sorted merge on outer keys with big-integer coefficients. Then every inner integer is `≥ 0`, `< 2^(22·114688)`,
 with every base-2^22 digit `< 2^21`. The list (outer key, inner mod 2^61−1) equals flint's list exactly.
- `D3_Rfree`: flint's list (equal to the kernel's by `D3_nonneg`) ends with outer key 0 and a nonzero value.

## The argument outside Lean (what a reader must check)

1. **Sparse arithmetic is polynomial arithmetic** (study `stable-core-firing`'s `add`, `mul` on canonical inputs; unchanged, now 14
 five-bit fields, exponents < 16 checked by `wf`). Same status as study `stable-core-firing`: standard, not proved in Lean.
2. **Two-level decoding lemma (new).** For the Δ3 bound: Δ3 is an integer combination of products of at most three
 inputs. With `inputs_ok`, every monomial of Δ3 has degree ≤ 3 in `a, c, s, r, u3, v6, x9, y12, R1, R3` and ≤ 6 in
 `b10, R2, R4`. It is also w-homogeneous of degree 6, so the `b4` exponent is determined by the rest.
 - **Outer key.** Outer exponents stay `< 16`, so adding keys adds the exponent vectors with no carry. `group`
 puts each term in exactly one outer class: a fold that inserts every term once.
 - **Inner index.** Inner exponents fit the radices 4, 7, 4, 4, 4, 4, 4, 4, so `idx` is injective within a
 class.
 - **Digits.** Coefficients are `< 2^21` in absolute value (`d3Bound_lt`). So each inner integer is the balanced
 base-2^22 expansion of that class's coefficients, and "all digits `< 2^21`" means all coefficients are `≥ 0`.
 - **Homomorphism.** Evaluation at the inner point is a ring homomorphism, and outer-key arithmetic is that of
 monomials. So the canonical two-level form computed from the inputs' forms is Δ3's form.
3. **Positivity at positive points**, **Routh–Hurwitz / Lemma 5.7 logic**, **study `no-hopf-reversible-certificate`'s chart** (a bijection onto the
 positive steady-state set) and **identity (4.11)**: as in study `no-hopf-reversible-certificate`'s REPORT and study `stable-core-firing`'s (not in Lean here). This
 study does not redo `Algebra.lean`, whose ring identities are network-independent; study `stable-core-firing`'s copy applies verbatim.
4. **What is still missing for a Lean proof of NINE_R:** Δ4 > 0, B2+ > 0, T > 0 (with the 666 squares), all at
 positive points.

## Timings (`build.log`, clean, one module at a time, Lean 4.24.0, shared 2-core / 8 GB machine)

325 s total. CharPoly6 45 s / 5.7 GB (largest), CharPoly5 31 s / 4.0 GB, Delta3 31 s / 4.2 GB, Small 24 s / 2.5 GB,
CharPoly9 (9×9 determinant) 24 s / 3.2 GB, 7×7 and 8×8 minor chunks 10–21 s / 1.6–2.9 GB each. `Forge.lean` 43 s / 2.4 GB.
lake's default parallel build runs out of memory here (two CharPoly modules at once). Use `lean/build_seq.sh`.

## Forged negatives (`lean/Forge.lean`, all refused; `forge.log`)

The checkers refuse:
- by sparse positivity: c5 (it has negative coefficients) and −Δ2;
- by the count check: X with a term dropped;
- by `inputOk` and `wf`: `inputOk 2 c1` and a reversed list;
- by the digit check: c6 and c5 in two-level form, and −Δ2 in two-level form;
- by the borrow (high bit): Δ2's key-0 inner integer with 1 subtracted, and the same integer with −1 planted at
 slot 1000;
- by the hash comparison: one changed hash;
- by `leFW`: the field-wise order for `1 ≤ 32` (a^1 vs b4^1);
- by the bound test: Δ3's L1 bound does not fit 18 bits;
- by the comparison: `charCoeff 3 ≠ c4`.

Sanity flip `forge_flips/Flip1.lean` (F6 stated `= true`) is rejected by Lean. With `ulimit -s unlimited` and
`--tstack=4000000` it exits 1. With the default stack, Lean aborts with a stack overflow while printing the error
(exit 134). This is the same behaviour as study `stable-core-firing`'s Flip2.

## Feasibility measurements (why Δ4 / B2+ / T are not done)

- **Kernel sparse arithmetic.** About 1 ms per merge step, measured. Small.lean took 24 s for about 12k pair
 products. Plain sparse Δ3 (554k products in c3·Δ2 alone) would take more than an hour, and Δ4 / T would take
 days to years.
- **One-level Kronecker (study `stable-core-firing`'s method).** Only one grading exists, the w-degree; there are no others (`grade.py`).
 T's box after dropping b4 is 6^8·10^3 ≈ 1.7·10^9 slots per y12-slice, against 3.1·10^6 for NINE. Not feasible.
- **Two-level Kronecker (this study).** Volume = outer keys × inner box (`split2.py`). Minimum measured over the
 splits tried:

 | polynomial | terms | outer keys | inner box | slots | waste |
 |---|---|---|---|---|---|
 | Δ3 | 88,721 | 8,400 | 1,536 | 1.3·10^7 | 145× |
 | Δ3, used in Lean | 88,721 | 519 | 98,304 (114,688 with input-bound radices) | 5.1·10^7 | 575× |
 | Δ4 | 3,961,080 | 104,626 | 5,000 | 5.2·10^8 | 132× |
 | B2+ | 1,851,346 | 60,322 | 5,000 | 3.0·10^8 | 163× |
 | T | 79,847,380 | — | — | ≳ 10^10 (est.) | — |

 The waste is never below about 130×. Δ4 at 32 bits/slot is at least about 2 GB of final integers. The kernel
 needed about 25× the encoded size for Δ3 (4.2 GB for about 140 MB), so Δ4 would need tens of GB. Per-key
 extraction (`mulAt`, one outer key per evaluation) was tried for Δ3 and took 10 s / 2 GB per key (3,136 keys),
 because the grouped inputs are recomputed. Abandoned.
- Note: an exact flint run at 2.4 GB in 63 s (study `no-hopf-reversible-certificate`) versus this. The bottleneck is the kernel's evaluation model,
 not the mathematics.

## Plan for the rest (not run; nothing was run on the Mac)

1. **Mathematics first:** find structure that removes the waste.
 - Δ4 and T, as polynomials in R1..R4, might factor through study `no-hopf-reversible-certificate`'s chart. Every R_i enters only through
 `u2 = R1 u3` and `e1 = b10 (1+R1) s` (and the analogues).
 - Equivalently, write T = Σ_i A_i(p) · B_i with small `A_i` and kernel-checkable `B_i`.
 - Or a coarser chart where T is denser.
 - Without that, a kernel check of T means touching about 10^10 slots.
2. **If Δ4 alone is wanted:** split Δ4 by outer slices (y12 = j, R1 = i). Compute each slice from the full Δ3 in Δ4's
 encoding, and give each slice its own file and process (`build_seq.sh` pattern). Estimated 25–50 theorems at
 about 4–8 GB each. That needs a machine with ≥ 16 GB free per process. The rhreplay container's limits
 (lean-mac-container-builds skill) were not read in this study. Check them before trying.
3. Then B2+ the same way, and T only after step 1.

## Reproduce

```
cd results/no-hopf-reversible-lean-partial
python3 -I gen_niner_cert.py && python3 -I gen_hashes.py # regenerates Data.lean, HashD3.lean (byte-identical)
cd lean && ./build_seq.sh && lake env lean Forge.lean && lake env lean Audit.lean
```
(Lean toolchain `leanprover/lean4:v4.24.0`, no Mathlib; python-flint 0.9; run on a machine with ≥ 6 GB free.)
