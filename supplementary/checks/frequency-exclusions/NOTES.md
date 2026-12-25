# check `frequency-exclusions` — independent check of study `frequency-exclusions` (`results/frequency-exclusions/`)

Read-only on the study; all files here. One core, every job
< 10 min, `python3 -I`, one Lean process (peak 3.73 GB). The `.pkl` files were audited first: `pickletools` disassembly
and an allow-listed unpickler show only numpy array/scalar reconstruction (no other globals). None was needed.

## Verdicts

| # | claim | verdict |
|---|---|---|
| 1 | Clamped fold lemma `b6 = 0 => b5 > 0` (M, E, ME + mirrors) | **CONFIRMED.** kernel-checked for NINE (Lean rebuilt), exact, independently checked for NINE_R (now three implementations) |
| 1a | `b5(Mp)`, `d5(ME)`, `d5(MppF)` have only positive coefficients; `b6(MpE)`, `b6(MpF)` > 0 | **CONFIRMED** (both nets) |
| 2 | Theorem P1 (every species, stable states, low and high w) | **HOLDS as a pointwise statement.** The wording overclaims (see W1, W2) |
| 2' | Theorem P2 (ME, MppF, every state, incl. `b6 = 0` and `b6 < 0 = d6`) | **HOLDS.** The case split is complete; check `stable-core-firing`'s two edge cases are closed |
| 3 | Limit fold lemma `d6 = 0 => d5 > 0` (M, Mpp) | **CONFIRMED** (A NINE, B NINE_R) |
| 3' | Edge lemma `d6 = 0 => b5 d5 - b6 d4 > 0` (NINE; M and Mpp) | **CONFIRMED** at exact, independently checked. check `frequency-exclusions` also checked Mpp directly, not just by the mirror |
| 4 | Mirror symmetry | **CONFIRMED** for all 9 species (the study checked only X = M, ME) |
| 5 | "ME/MppF never fire"; "M/Mpp never fire at stable states" | **NOT REFUTED** (computed). 12 hunts; the only float positives were rounding, and exact rechecks clear them |
| — | "Necessary condition" paragraph | **WRONG AS WORDED** (W3). It can be repaired |
| — | KP4: "sup margin 0, reached only at the edge" | **UNINFORMATIVE** (W4) |

## 1. Lemmas: independent rebuild

The build is `checklib.py`. It uses sympy only and imports no study code. Reactions and cycle fluxes were typed by check `frequency-exclusions`,
`N v = 0` is asserted, and `a_k` comes from principal minors (DomainMatrix over `Z[c]`). Checks in `check_exact.py`
(log `check_exact.log`):

- **E0.** `a_k` equals `np.poly(J)` at 50 random points per network, with 3 zero roots. Degree 6.
- **E1.** The Lean literals `a5NINE` (86 terms) and `a6NINE` (25 terms) equal check `frequency-exclusions`'s `a5` and `a6` at `c1 = 1`. This
 ties the Lean statements to the actual network.
- **E2.** Every clamped certificate gives `sigma b5 - mu b6 >= 0` coefficientwise and nonzero.
 - NINE term counts: 57, 83, 122.
 - NINE_R term counts: 1332, 1740, 4182. These are the study's counts.
 - Non-vacuity: `b6` has coefficients of both signs for M, E, ME, Mp, Mpp, F and MppF.
- **E3, E4.** The limit fold lemma (112 / 2368 terms) and the ME identity `(hM+hE) d6 - b6` (29 / 464 terms) hold.
- **E5.** The 457-term `mu` of `cert_NINE_M_Lam.json` was rebuilt against check `frequency-exclusions`'s polynomials and gives a 3906-term
 `P >= 0`. The mirrored certificate passes for Mpp.
- **E6.** The mirror maps the reaction set to itself, fixes every `a_k`, and maps `b_k, d_k` of X to those of
 mirror(X) for all 9 X.
- **E7.** Five forgeries are refused:
 - `sigma` without hME;
 - `mu = 3`;
 - the ME certificate on MppF;
 - the Lam certificate with the `d6` sign flipped;
 - the limit `sigma` without `v5`.

**Lean.** Copied to `lean_copy/` and rebuilt with `rebuild.sh` (log `lean_copy/rebuild.log`).

- The five study-H modules are byte-identical to ``sign-lemmas-and-witnesses`/lean` (sha256).
- No `sorry`, no `native_decide`, no `implemented_by` or `extern`.
- All 13 theorems depend on `propext` only.
- The study's 10 forgeries and 6 new check `frequency-exclusions` forgeries (`CheckForge.lean`) are refused, including mu dropped and ME/MppF
 certificates swapped.
- Both flips are rejected (`S11Flip`, `CheckFlip`).

Statement ties checked by `#print`:
- `clampOK X sigma mu (coeffF NINE 5) (coeffF NINE 6)`, where `coeffF` is computed from `nineRx`;
- species indices 1, 4, 3, 5, 6, 8 are M, E, Mpp, F, ME, MppF;
- `at0` and `dvar` are clamping and the derivative (`a_k` is multilinear in h, which check `frequency-exclusions`'s `bd` asserts);
- `allNonneg` / `isEmpty` act on lists kept merged and zero-free by `ins`, so "nonempty and nonnegative" means P > 0
 on the open orthant.

Lean fixes `c1 = 1`. This is legitimate because `a_k` is homogeneous of degree k in c, and the study's `sigma` and
`mu` match after `v1 = c1 = 1`. The REPORT should say so (replacement R2).

## 2. Theorems P1 and P2: line-by-line

**Algebra re-derived.**
- `Re(P conj R)(0) = a6 b6`.
- `K1(0) = d5 b6 - d6 b5`.
- `K1 = -d1 u^5 + O(u^4)`.
- `d1 > 0`, since every species is consumed by some reaction.

**Case analysis.**
- P1, `b6 < 0`: `a6 > 0` forces `d6 > 0` and `t_f in (0, h_X)`, so `K1(0) = -d6 a5(t_f) < 0` by Lemma A5.
- P1, `b6 = 0`: `d6 > 0`, and by the clamped lemma (or `b5(Mp) > 0`) `K1(0) = -d6 b5 < 0`. `R(iw) = iw b5 + O(w^2)`
 is nonzero for small w > 0.
- MpE and MpF: `b6 > 0` always (E2), so the `b6 = 0` case is empty. All 9 species are covered.
- P2 splits on `b6 > 0`, `b6 = 0`, `b6 < 0` and on the sign of `d6`, which gives 5 cases. The identity rules out
 `b6 >= 0 >= d6` except through the listed cases. The split is exhaustive and each case gives a strict sign.
- The degenerate case `R(iw) = P(iw) = 0` (check `stable-core-firing`) cannot occur near `w = 0` or `w = infinity`.

**Lemma A5 dependence.** P1 uses A5 for NINE_R (exact, independently checked, check `sign-lemmas-and-witnesses`). A numerical check at 992 NINE_R folds and 1019 NINE
folds found the normalised `a5(t_f)` at least 0.12 and 0.062 respectively (`claims.log`, L3).

**Flaws found.**
- **W1 (overclaim, important).** `w0` and `w1` depend on the state and no bound is given. So P1 and P2 exclude low
 and high frequencies only **one state at a time**, not uniformly. In particular nothing stops firing frequencies
 `w/b1 -> 0` along a sequence of states that tends to the boundary or to the corner. REPORT line 16 ("every low- and
 high-frequency route is now closed by proof") and item 3 ("every ... decoy Hopf point is a mid-frequency event")
 need replacement R1.
- **W2 (minor, in the study's favour).** P1 uses only `a6 > 0`, not full Hurwitz stability. The theorem can be stated
 for all states with `a6 > 0`.

## 3. Line-picture claims (computed, `check_claims.py`, exact Hurwitz minors on float-rounded coefficients)

- **"On `d6 = 0 < b6` lines every state is stable."** 294 NINE lines and 103 NINE_R lines, with `h_M` over 10^±8.
 One NINE line failed. It is an artifact: the float residual `d6 = -2.9e-14` makes `a6 < 0` for
 `h_M > b6/|d6| = 1.1e10`. This claim is computed and should be labelled so (R3).
- **"Stable states unbounded above when `d6 > 0`."** This needs `D_M` to be Hurwitz. It held in 1087 NINE states
 and 510 NINE_R states, with no exceptions. It is computed, not proved, and the REPORT presents it as fact (R3).
- A first float run with a relative root tolerance gave false "unstable" verdicts. Root-based stability tests near
 folds and at large `h_X` are unreliable; the study's `rhopf.py` uses the same method.

## 4. Counterexample hunts (`check_hunt.py`, `hunts.log`, `recheck.log`)

**Objectives.** check `frequency-exclusions` used non-degenerate, term-wise normalised polynomial margins:
- ME: `max_u min(K1, -G1)`;
- M on lines with `h_M` eliminated, type B: `max_u min(F1, F2)` of the fold state;
- M, other lines: the ME-style margin, then a Hurwitz check on the firing ray.

**Runs.**
- Starts: random log-uniform (±8), plus "corner" starts where `b6/|b6|` and `d6/|d6|` were solved to ±1e-6..1e-3.
- M got 40–667 corner starts per run.
- ME got none. The ME identity gives `(hM+hE) d6 - b6 > 0`, so **the corner `b6 = d6 = 0` does not exist for ME in
 the open orthant**; it is reachable only at the boundary.
- Nelder–Mead from the best 12 starts.
- 12 runs: NINE and NINE_R × {ME, M} × 3 seeds.

**Results.**
- Best ME values were within ±7e-16 of 0. Every float value ≥ 0 sits at `u = 0`, with `b6 < 0 < d6`, at extreme
 parameters where `a5(t_f)/scale -> 0`.
- `check_recheck.py` re-decided all 6 such optima exactly (rational inputs, real-root isolation in u). In each,
 `K1(0) < 0`, `a5(t_f) > 0`, and zeta never enters open Q2. **No firing.**
- Best M values were -1e-7 to -1.6e-6, all at type-A states near the orthant boundary (`b6, d6 -> 0` in absolute
 scale). The control MpE finds stable firing at once (`hunt_NINE_ctrl_1.json`).

**Mid-frequency.** The interior optima for M sit at `u/b1^2 ~ 1e-11` to `1e-18`, i.e. at the low-frequency end, not
mid-frequency. check `frequency-exclusions` found no mid-frequency approach towards Q2.

**W4.** The study's KP4 "sup margin 0" is reached trivially:
- for ME, whenever `b6 < 0 < d6`, zeta(0) lies on the negative real axis, which is part of the boundary of Q2;
- on every type-B line of M, the firing threshold tends to `t_f` as `u -> 0` (check `stable-core-firing`).

The study's margin `min(X1, X2)/||(X1, X2)||` mixes scales (`sc*K1` vs `G1`). Its "-0.0" entries are therefore
neither evidence of a near-counterexample nor strong evidence against one.

**W3.** "Every open half-plane through 0 meets the open Q2" is false: the lower half-plane and the right half-plane
miss it. The argument still works if the perturbation can reverse sign, because one of two opposite open half-planes
meets Q2 (R4). The claim for D's imaginary roots needs a similar transversality ("the perturbation is not tangent to
the curve") and should stay at written proof.

## Replacement text

- **R1** (lines 15–17 and item 3): "Every low- and high-frequency route is closed **pointwise**. At each fixed state
 there are `0 < w0 < w1` with no firing outside `[w0, w1]`. No bound on `w0`, `w1` that is uniform in the state is
 proved, so firing at arbitrarily small `w/b1` along a sequence of states is not excluded. Decoy Hopf points at
 stable states occur at `w` in `(w0(state), w1(state))`."
- **R2** (Lean): "Lean statements are dehomogenised (`c1 = 1`, `c2 = f`). Since `a_k` is homogeneous of degree k in
 c, this is equivalent to the homogeneous certificates in `clamp_certs.py`. The link from `coeffF` to the
 characteristic polynomial (Cauchy–Binet) and from a nonempty nonnegative merged list to positivity on the orthant
 is argued by hand."
- **R3** (Reduction): "On lines with `d6 > 0` the stable states are unbounded above **if `D_X` is Hurwitz** (computed;
 check `frequency-exclusions`: no exception in 1597 states). On edge lines `d6 = 0 < b6`, stability of every state is computed (check `frequency-exclusions`: 397
 lines, no exception)."
- **R4** (Necessary condition): replace "every open half-plane through 0 meets the open Q2" with "a perturbation
 that moves the root across the axis in both directions produces circles in two opposite open half-planes of
 directions, and one of any two opposite open half-planes meets the open Q2".
- check **`exact-steady-state-counts`** (KP4): "sup margin 0 is attained trivially at `u -> 0` (zeta(0) on the boundary of Q2 when `b6 < 0 < d6`;
 threshold `-> t_f` on type-B lines). It is not an indicator of a near-counterexample."
- check **`elliptic-family`** (P1 statement): "any positive state with `a6 > 0`" (P Hurwitz is not needed).
- check **`degree-witnesses-open-residual`** (new fact): "For ME, `b6 = d6 = 0` is impossible in the open orthant (ME identity), so the only corner for
 ME is at the orthant boundary."

## CLAIMS.md rows (check `frequency-exclusions`)

| claim | status |
|---|---|
| Clamped fold lemma, M, E, ME + mirrors | **A** (NINE, Lean, propext only, tied to `nineRx` via E1) / **B** (NINE_R: flint, study sympy, check `frequency-exclusions` sympy) |
| `b5(Mp)`, `d5(ME)`, `d5(MppF)` all positive; `b6(MpE)`, `b6(MpF)` all positive | A (NINE: first three; b6 rows B) / B (NINE_R) |
| Limit fold lemma `d6 = 0 => d5 > 0` (M, Mpp) | A (NINE) / B (NINE_R) |
| Edge lemma `d6 = 0 => b5 d5 - b6 d4 > 0` (NINE, M and Mpp) | B |
| Mirror symmetry (network, `a_k`, `b_k`/`d_k` for all 9 species) | B |
| Theorem P1 (pointwise in the state; `a6 > 0` suffices) | C (on A/B lemmas + A5) |
| Theorem P2 (ME/MppF, every state, edges `b6 = 0`, `b6 < 0 = d6`) | C |
| Uniform (state-independent) low/high-frequency exclusion | **W** (not claimed correctly; open) |
| "Every state stable on `d6 = 0 < b6`" / "stable unbounded above for `d6 > 0`" | D (was stated as fact: W) |
| (I) and (II) imply "ME never fires" | C |
| Necessary-condition paragraph | C after R4 (**W** as written) |
| ME/MppF never fire; M/Mpp never fire at stable states; N2 > 0 on `b6 > 0 > d6` | D (check `frequency-exclusions`: 12 hunts, 6 optima exactly re-decided, no firing) |
| KP4 margin-0 interpretation | W (degenerate objective) |

## Files and CI

- `checklib.py` (independent build), `check_exact.py` / `check_exact.log` (E0–E7).
- `lean_copy/` with `rebuild.sh`, `rebuild.log`, `CheckForge.lean`, `CheckFlip.lean`, `CheckAudit.lean`.
- `check_num.py`, `check_hunt.py`, `run_hunts.sh`, `hunts.log`, `hunt_*.json`.
- `check_recheck.py` / `recheck.log`.
- `check_claims.py` / `claims.log` / `claims.json`.
- **CI:** `./ci.sh`, 90 s on one core (`ci.log`: "check `frequency-exclusions` CI OK"). The Lean rebuild is separate: `lean_copy/rebuild.sh`,
 about 2.5 min, peak 3.73 GB.
