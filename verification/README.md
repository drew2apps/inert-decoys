# Verification package: decoy-induced oscillation in the dual futile cycle

Statement numbers here, in STATEMENTS.md and in `verify_all.py --list` are those of version 1.1 of the papers; comments and
messages inside the other scripts still use those of version 1.0.

This folder rechecks the computer-assisted statements of four papers from the reaction lists, with planted errors
that must be caught:

- **I** "Which inert decoys make the dual futile cycle oscillate? A Hopf classification …" (Table 7 in Appendix H);
- **II** "Where the dual futile cycle cannot oscillate …" (Table 1 in Appendix A);
- **III** "When does one slow decoy create a purely imaginary eigenvalue pair in a bistable switch? …" (general
  theory; Section 11 and supplement Table S2);
- **IV** "Three sites is the threshold for Hopf bifurcation in sequential distributive phosphorylation …" (Theorem 1).

`STATEMENTS.md` lists every computer-assisted statement of the four papers with the item that rechecks it and its mode
(`--quick` or `--full`), or says that it is not in this package and why (open conditions, evidence such as
floating-point continuations, and a few computations that are not wired into an item). Nothing here depends on the code that found the
certificates. The verifiers only check them.

## What is checked

The two networks are typed once in `lib/network.py`:

- **DFC**, the dual futile cycle with irreversible binding: 9 species, 8 reactions.
- **DFC_R**, the same cycle with reversible binding: 12 reactions.

The other reaction lists in this folder are typed again on purpose. These are `lib/builder2_modp.py`, the
standard-library chart checker `lib/zero_trust_check.py`, and the layer, slow-flow, scarce-enzyme, orbit and
design models. A typo in any one copy then shows up as a disagreement.

**Builder 1** (`lib/builder.py`) works with symbolic polynomials (python-flint). It forms the Jacobian
J = N diag(v) Yᵀ diag(h) in flux coordinates. The coefficients of det(λ − J) are sums of principal minors, each
found by memoised Laplace expansion. Two structural facts are checked: the factor λ³, and that the polynomial is
affine in h_X. The output is r_k = a_k at h_X = 0 and D_k = ∂a_k/∂h_X.

**Builder 2** (`lib/builder2_modp.py`) is numeric and independent. It evaluates det(s − J) modulo a 61-bit prime
at 10 values of s by Gaussian elimination, then interpolates. It uses no symbolic algebra and no flint. Every
check marked "builder 2" compares the two builders. The item `build` compares them directly at 9 random points
for each network.

| item | paper statement | how it is checked |
|---|---|---|
| `build` | polynomials from the reactions | builder 1 and builder 2 agree for DFC and DFC_R, mod 3 primes |
| `coefwise` | Lemma B.2(i); parts of "r Hurwitz" (Thm B.6, B.10); Gv, κ, Ĥ3 (Prop. B.4) | the polynomials have no negative coefficient; term counts as recorded |
| `pencil-D1-4`, `pencil-D5-sliced`, `pencil-D5` | Thm 4.4 for DFC | Δ1…Δ4 of r + tλD are coefficientwise positive; Δ5 under the chart of {r6 > 0} has 13,550,503 terms, none negative, by two routes |
| `33aR` (full) | Thm 4.4 for DFC_R | 876 slices, 8.1·10⁹ terms (64.5 core-hours), then a second implementation (recipe, 89.0 core-hours: 77.5 for the expansions and 11.5 for the point values, the measured sum of the per-slice times of the recorded run) |
| `D6pos-*` (full) | Prop. 4.5 (Table 2) | three charts of {D6 > 0}: P2, P1a and P1b (4.9M, 32.1M and 235.6M terms), plus a second implementation |
| `r-hurwitz`, `Y-A`, `Y-B` | Thm B.6: r Hurwitz on R0; Y > 0 | the chart image is regenerated, then checked by a **standard-library-only** checker (see below) |
| `FB-*`, `R234-i`, `R234-iii` | Prop. B.1; App. D item 2; Lemma B.2(ii) (Thm B.6) | both region charts of R0, slice by slice and streamed; exact point identities; slice sums equal builder 2 |
| `dq-face`, `dq-orthant` | D(q0) < 0 (remark after Prop. B.3) | coefficientwise: 92,865 terms on the DFC face (quick); 14,812,669 terms for DFC_R (full) |
| `m1` | z0 ≥ δ1 (remark after Prop. B.3) | σ1 certificate (155 terms); σ0 has 190,483 terms, none negative |
| `face-*` | Prop. B.4 (Table 3) | six certificates M·T = Σ S_g·g + S0; S0 is checked to have no negative coefficient, then a mod-p identity is checked against builder 2 |
| `O3-*` | Prop. B.8: Q3, U for DFC_R | certificates on c2 = 0, with S0 of 469,836 and 955,786 terms |
| `33bR-*` (full) | Thm B.10, (R1) and (R3) | DFC_R charts in binding-flux variables, with expansion (recipe; 0.2 to 3.8 core-hours each); `33bR-R4` is **not yet run** (estimate only) |
| `dfcr-smoke` | the same pipeline | a small condition, reproduced record by record |
| `witness` | App. D item 3 (exact points; evidence) | exact rational arithmetic; these are evidence, not proof |
| `layer`, `layer-all`, `layer-compact` | II Thm 4.3 | exact Lyapunov identities and LDLᵀ positivity for 24 segments and the single classes; tiling of the families; a plain-Fraction point check; a second, compact verifier |
| `slowflow` | II Sec. 5 (C2), (C3), Prop. 4.4 | exact resultants and Arb balls in two parametrisations; four planted algebraic errors must be rejected |
| `orbit` (full) | Thm 3.7 | validated periodic orbit, 28 phases, 160-bit balls, one uninterrupted run |
| `scarce`, `scarce-*` | II Prop. 3.7 | interval certificate of the log-norm of the second compound, ε* = 3·10⁻⁶ and 7·10⁻⁸ |
| `design` | Prop. 3.8 | four Hopf points certified by Liu's criterion in 1000-bit balls; brackets compared with the recorded ones by overlap and with the printed digits |
| `chart-den` | Lemma C.1 | the charts themselves: denominators positive, image in the region, injective and onto (exact identities), samples |
| `nohopf` | Thm 2.1, Lemma 2.3 | the chart polynomials, Δ2..Δ4, B2+, T with its 666 squares, identities (H25), (H5) |
| `sign-lemmas`, `BT`, `stable` | Lemma 2.2, Prop. 4.3, Cor. 3.1, Example 2.5, Prop. 3.2, Prop. 3.3 | coefficientwise certificates (two builders); exact BT coefficients; 29 exact stable points |
| `relax`, `relax-T0`, `relax-indep`, `relax-transport` | Thm 3.5 | folds, arcs, slow flow, wedge, T0 (two computations); (G6) by validated transport |
| `second`, `second-transport` | Example 3.6 | (G3)–(G5) exactly and in balls; (G6) by validated transport |
| `nsite`, `nsite-all` | Lemma 5.1, Thm 5.2 | closed form, base states, Sturm isolation at Table 5 and lifts, double zero, binding variants |
| `identities` | proofs of Sections 4 and App. B, D | the polynomial identities used in the written proofs (sympy) |
| `pencilR-D3D4` | Thm 4.4 for DFC_R | Δ3, Δ4 of the pencil, sliced (33,846,152 terms) |
| `R2R-face`, `window-R`, `R3-R`, `Y-R`, `r-hurwitz-R` | Sec. B.4, Lemma B.7, Prop. B.9, Thm B.10 | the DFC_R facts that are certified (the open conditions (OC1), (OC2) are not); the face N < 0 in `R2R-face` is no longer used |
| `*-impl2` | Prop. B.1 | the second chart implementation (`lib/chart2.py`) with image counts equal to the first; `Km1-impl2` is **not yet run** (its time and memory are estimates) |
| `lyapunov` | Prop. 3.8 | the second certificate on the same exact model: Krawczyk enclosure of the Hopf point, quotient Hurwitz, transversality, all nine eigenvalues separated; l1 by Kuznetsov's formula in two rational bases; enclosures compared with the `design` brackets by overlap; an independent 60-digit computation (Hassard–Kazarinoff–Wan formula) must lie inside every enclosure |
| `scarce-mu0` | II Prop. 3.7 | the closed form μ0 by two implementations |
| `lean` (full) | Thm 2.1, Lemma 2.2, Prop. 4.3, Prop. 3.3 | Lean 4.24 kernel checks (`lean/README.md`) |
| `leaf3-*` | I Prop. B.9 for DFC_R, leaf (III) | four positivity certificates (N3 on V3 ≥ 0; Qh3, Qh2, Qh1 on T1 ≥ 0) and the coefficient facts of the convexity argument, with an own builder and a mod-p identity check against a Hessenberg characteristic polynomial (`leaf3-Qh1` full: 2 GB) |
| `nonosc-counts` | II remark after Thm 4.3 | exact numbers of positive steady states at ten classes of family (i) |
| `gt-markevich`, `gt-markevich-sym` | III Thm 28, Prop. 29 | Hurwitz determinants of the Markevich model in the steady-state chart (three implementations), clamped polynomials (two), and the rebinding rate symbolic |
| `gt-cex` | III Prop. 17 | the regular switch that no decoy tips: Gröbner basis, siphons, two exact decisions |
| `gt-onesite` | III Prop. 26 | the sign patterns of K1, G1 for the one-site cycles, two implementations |
| `gt-census` | III Sec. 10 (published switches) | 35 firing pairs, 34 forced, all transversal; bound fractions; two implementations |
| `gt-cascade` | III Remark 27 | the 14-species cascade crossing (Sturm counts, Liu) |
| `gt-threesite` | III Sec. 10 (three-site cycle) | exact decisions at the 3-site saddle (two implementations) and at the two multisite Hopf points |
| `gt-random`, `gt-random-full` | III after Thm 5 (evidence) | the index theorem on random exact (state, species) pairs: 1,956 (quick), 174,745 (full) |
| `ns-base`, `ns-lean` | IV Thm 1 and the table of instances | six exact crossings rebuilt from the reaction lists (Sturm counts, Liu's criterion, l1 in 1200-bit balls), equal to the stored certificates; n = 1 exclusion; Lean endpoint files regenerated and kernel-checked (full) |

The scripts of the `gt-*` and `ns-*` items are kept under `checks/companion/src/` in the folder layout of the
repository they come from; `checks/companion_checks.py` copies that tree to `out/companion_work/` and runs there.

`python3 -I verify_all.py --list` prints every item with its time and memory estimate.

## How to run

```
python3 -I verify_all.py --quick --mem-mb 1500   # 44.7 min measured on a shared 2-core VM (55 items, 65 controls)
python3 -I verify_all.py --full         # everything; see --list (the DFC_R pencil alone is about 65 core-hours; `lean` needs Lean 4.24.0)
python3 -I verify_all.py --only face-W3,layer
python3 -I verify_all.py --help
```

`--mem-mb N` caps the **address space** (virtual memory, `RLIMIT_AS`) of each item, not its resident memory. The quick
set needs **`--mem-mb 1500` or more**: the item `r-hurwitz-R-smoke` has a resident peak of about 1.4 GB and fails
with `MemoryError` under 1400. Unknown arguments are rejected.

Each item runs as a separate process and ends with a line `RESULT OK {...}` or `RESULT FAIL {...}`. Each planted
control runs the same check with one deliberate error, and it must end with `RESULT FAIL`. The table at the end
lists every item (PASS/FAIL, time, peak memory) and every control ("detected" or "NOT DETECTED"). The last line
is `ALL OK` only if every item passed and every control was detected. Logs go to `out/logs/` and the table to
`out/results_<mode>.json`. The quick run ends with

```
55 of 55 items passed; 65 of 65 controls detected; total 44.7 min
ALL OK
```

The layer certificates (about 109 MB) are in `data/layer/`; `VERIFY_DATA` can point to another copy. `MANIFEST.json` lists
every file of the package (code, certificates, data and recorded outputs; not `out/`) with its SHA-256; the quick item
`manifest` checks them all.

## Requirements

These versions were used. Others probably work, but they are not tested.

| package | version | used for |
|---|---|---|
| Python | 3.13.18 | everything (`python3 -I`) |
| python-flint | 0.9.0 | exact polynomials (fmpz_mpoly, fmpq_mpoly) and Arb balls |
| sympy | 1.14.0 | exact resultants, root isolation, some builders |
| numpy | 2.5.3 | floating-point nodes of the orbit and the design continuation (not trusted by the proofs) |
| scipy | 1.18.1 | ODE solver for the numerical orbit (not trusted) |
| mpmath | 1.3.0 | 50-digit cross-checks and interval steps of `relax-indep` (the certified Lyapunov coefficients use Arb) |
| highspy | 1.16.1 | **not needed** to verify; it was only used to find certificates (linear programs) |
| Lean | 4.24.0 | only the full item `lean` (`lean/README.md`); not needed for anything else |

Memory: every quick item stays below 1.5 GB resident (but see `--mem-mb` above). Some full items need more: `lean` 5.7 GB, `leaf3-Qh1` 2.0 GB, `r-hurwitz-R` 2.5 GB, `pencil-D5` about 3 GB, `dq-orthant`
about 2.5 GB, `FB-Km1` 5.5 GB, `33bR-Wz` 13 GB, and `33aR` 4.6 GB per worker.

## Checking a certificate by hand

**Positivity certificates** (`certs/dfc_face/*.json`, `certs/dfcr/*_c2zero.json`). A file holds a target T, gates
g (polynomials that are ≥ 0 on the region), a multiplier M and multipliers S_g. M and the S_g have nonnegative
integer coefficients. Keys are exponent vectors in the order of `"variables"`. The claim is that

  S0 := M·T − Σ_g sign_g·S_g·g  has no negative coefficient.

Then T ≥ 0 wherever every gate is ≥ 0, because M > 0 on the open orthant. To check one by hand, take the
smallest, `certs/dfc_face/q3.json` (M has 25 terms, S_GB0 has 5 and S_T0 has 6):

```python
import sys; sys.path.insert(0, '.')            # run from this folder
import json
from lib import dfc_face as F
P = F.derive(need=()); ctx = P['ctx']
c = json.load(open('certs/dfc_face/q3.json'))
M = F.poly_from_json(ctx, c['M']); S = {g: F.poly_from_json(ctx, s) for g, s in c['S'].items()}
S0 = M * P['Q3'] - S['GB0'] * P['GB0'] - S['T0'] * P['T0']
print(len(S0), min(int(x) for x in S0.coeffs()))     # 8412 terms, smallest coefficient > 0
```

The definitions of Q3, GB0 and T0 in terms of r_k and D_k are at the top of `lib/dfc_face.py`. They follow the
paper's notation. You can rebuild them with any computer algebra system from the reaction list, and you can
evaluate both sides at a random integer point.

**Chart images** (`r-hurwitz`, `Y-A`, `Y-B`). `lib/zero_trust_check.py` uses only the Python standard library. It
reads an image file with lines of the form "exponents coefficient". It checks that no coefficient is negative,
that the file's SHA-256 is the recorded one, and that image(t) = Π den^deg · TARGET(chart(t)) at 3 random
integer points t below 2⁶⁴. TARGET (Δ5(r) or N2 = E·Y) is recomputed by the checker itself from its own copy of
the reaction list, using a division-free Berkowitz algorithm in exact rationals. The chart is a short list of
substitutions in `certs/charts/*.spec.json`, which you can read. A false identity survives one point with
probability at most DEG/2⁶⁴, and the checker prints DEG.

**Charts in general.** A chart is a substitution in which each new variable ranges over (0, ∞) and the
denominators are polynomials with positive coefficients. If the image of a polynomial, times the denominators,
has no negative coefficient, then the polynomial is ≥ 0 on the region. Each item that uses charts checks two
things: the image at a random point against the substituted polynomial, and the sum of the slices against an
independent evaluation. That the charts are bijections onto their regions with positive denominators is Lemma C.1
of paper I; its computational part (every denominator, carried through the later substitutions, has no negative
coefficient; the region's defining polynomials pulled back by the chart have none; the inverse maps and the
identities that make them positive on the region; random exact samples) is the item `chart-den`.

## What a rerun does not show

- The written arguments that turn these sign statements into the theorems are in the paper. They are not checked
  by machine.
- The `witness` item and every "evidence" line check finitely many points. Such checks are never used in a proof.
- The validated orbit, the scarce-enzyme certificate and the Hopf points use floating-point data (nodes,
  weights, guesses) only as inputs. Their checks use outward-rounded intervals or Arb balls.

## Layout

```
verify_all.py   items.py   README.md   STATEMENTS.md   MANIFEST.json   requirements.txt
lib/       builders, chart maps, streamed charts, standard-library checker, shared helpers
checks/    one script per item (and the copied verifiers: layer/, slowflow/, scarce/, design/, orbit/)
certs/     certificates                      data/   the layer certificates
expected/  recorded outputs and hashes that a rerun must reproduce
recipes/   large computations (DFC_R charts, DFC_R pencil, D6 > 0 charts) called by the full items
out/       written by runs (logs, regenerated images, work folders)
lean/      Lean 4 projects and build script (full item `lean`)
```

License: code Apache-2.0 (as the repository), certificates and data CC-BY-4.0.
