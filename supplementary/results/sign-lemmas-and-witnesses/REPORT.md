# study `sign-lemmas-and-witnesses`: hardening the decoy results and testing how far they reach

Independently checked in `sign-lemmas-and-witnesses` (checks/sign-lemmas-and-witnesses);
check `sign-lemmas-and-witnesses` corrections applied (marked [check `sign-lemmas-and-witnesses`]). status: A = Lean kernel (`decide +kernel`, no `native_decide`, no `sorry`); B = exact
computation by two implementations; C = written proof; D = computed (one implementation; "D-exact" if exact
arithmetic). No literature search in this study. "Every saddle" claims are proofs only where marked A, B or C.

## Bottom line

1. **The sign lemmas behind Corollary D1 are kernel-checked for NINE, computed from the reaction list** (kernel-checked, with two
 standard facts argued by hand: the principal-minor/Cauchy–Binet formula for the characteristic polynomial, and
 injectivity of Kronecker substitution). The kernel computes `a5`, `a6` of the 9×9 Jacobian in convex parameters
 and checks:
 - `a6|_{h_MpE=0}` and `a6|_{h_MpF=0}`: nonzero, all coefficients positive (8 terms each);
 - `a6` affine in `h_ME`, and `(h_M + h_E)·∂a6/∂h_ME − a6|_{h_ME=0} = P` with P all positive (29 terms); mirror
 statement for MppF;
 - Lemma A5: `f·c1·c3·a5 − a6·(c1 + f·c3) = P`, P nonzero with all coefficients positive (474 terms),
 `c1 = h_M + h_E + h_ME`, `c3 = h_Mpp + h_F + h_MppF`; hence `a6 ≥ 0 ⇒ a5 > 0` on the positive orthant;
 - every negative coefficient of `a6` sits on a monomial containing both `h_MpE` and `h_MpF`.

 29 theorems, axioms: none or `propext` only. 7 forged inputs refused, sanity flip rejected.
2. **NINE_R: the same statements, kernel-checked for the 400-term literal `a6` of NINE_R.** The literal equals `a6` of
 NINE_R by Cauchy–Binet (this study). It agrees with the exact characteristic polynomial of the numeric Jacobian at
 40 random rational points (`check_cb_points.py`; polynomial identity testing, so not a proof). Its sign pattern
 (400 terms, 112 negative) matches the earlier G1 computation. [check `sign-lemmas-and-witnesses`] The link is now **kernel-checked**: check `sign-lemmas-and-witnesses` kernel-checked
 `coeffF NINE_R 6 = a6NINER` from the reaction list (42 chunk theorems, `checks/sign-lemmas-and-witnesses/lean_chain/`,
 axioms `propext`, `Quot.sound`) and restated the five NINE_R sign lemmas about `coeffF NINE_R 6`; an exact symbolic
 expansion also agrees term for term (exact, independently checked). The 40-point check is no longer needed.
 Symbolic Berkowitz on NINE_R did not finish in 30 min. Corollary D1's "ME and MppF never" statement
 is now also shown for NINE_R (464-term certificates, no negative coefficient). Study Q had it for NINE only.
 [check `sign-lemmas-and-witnesses` replacement] Lemma A5 for NINE_R holds with the flux-weighted multiplier C1 = (1+r1)(hM+hE+hME),
 C3 = (f+r3)(hMpp+hF+hMppF): C1·C3·a5 − a6(C1+C3) has 15,504 terms, none negative (check `decoy-criterion` and check `sign-lemmas-and-witnesses`, independently,
 exact, independently checked). The NINE multiplier f·c1·c3 leaves 96 negative terms out of 7,056 and is the wrong weight. Not in Lean. A
 Kronecker certificate needs a box of 1.05 M positions, which is feasible in principle but was not attempted for
 memory reasons.
3. **All 14 decoy Hopf witnesses are upgraded to "simple imaginary pair, rest stable, transversal" in the kernel**
 (kernel-checked, with Routh–Hurwitz, the polynomial-identity-from-n+1-values argument and Theorem Q1's `∂F/∂α = λ r_X`
 argued by hand). For each witness the kernel checks:
 - `s·det(t·L1·diag(XA) − L2·A) = t^c (wd²t² + wn²) G(t)` at `t = 0..n`, i.e. the full characteristic polynomial
 of the extended Jacobian, built from the reactions;
 - `c` = 4 independent conservation laws;
 - G Hurwitz-stable (all coefficients and all Hurwitz determinants positive);
 - the clamped polynomial `r_X` as a determinant;
 - `Re(iw r_X(iw)·conj F'(iw)) ≠ 0`, with its sign.

 `Re dλ/dα < 0` at all 14, which agrees with study `decoy-criterion`. Each witness takes about 8 s and 1 GB. 8 forged certificates
 are refused and the flip is rejected; axioms: none.
4. **The double-zero point is a nondegenerate Bogdanov–Takens point, and a stable limit cycle is born** (D-exact,
 with a second implementation for `b` and `sign(ab)`). At study `decoy-criterion`'s explicit example (NINE + decoy on MpE):
 - `a = 76/509833`, `b = −1829692085/259929687889`, `ab < 0`;
 - unfolding transversality `det ∂(c0,c1)/∂(α,β) = W = 13357/2 ≠ 0`;
 - the other five roots are stable.

 On the Hopf curve leaving it, `l1 < 0` at `w = 1/2000 … 1/30` (−240, −4.1, −0.11, −0.027), so the Hopf is
 supercritical. Simulation at `w = 1/100`:
 - unstable side: a sustained cycle with Mpp peak-to-peak 0.148, 0.208 and 0.290 at 0.5%, 1% and 2% past the
 Hopf. Successive ratios are 1.41 and 1.39, against √2 = 1.414 for a cycle born at a supercritical Hopf;
 - stable side: decay.

 Random survey of 21 more BT points (14 NINE, 7 NINE_R):
 - all are nondegenerate (`a, b ≠ 0`, exact) and all have the other roots Hurwitz-stable (exact);
 - `sign(l1)` near BT equals `sign(ab)` at all 21 (once `w` is small);
 - [check `sign-lemmas-and-witnesses` replacement; the earlier "both kinds occur ... at 4 of 21 / 17" as a property of the binder is withdrawn (W)]
 Normal-form coefficients a and b are affine in the binder's on-rate kon at fixed (α, β), so the BT type is a
 property of the realisation (core state, α, β, kon). With kon = β/(2x_X): ab < 0 at 4/21 random BT points and
 ab > 0 at 17/21. At 5/21, sign(ab) changes as kon ranges over (0, β/x_X), and the exact l1 on the nearby Hopf
 curve changes sign with it (check `sign-lemmas-and-witnesses`). At study `decoy-criterion`'s example, ab < 0 for every kon: the decoy Hopf is supercritical for
 every realisation (exact l1 sign, two implementations).
 - "sign(l1) = sign(ab) near BT" is Kuznetsov's BT normal-form theorem (§8.4), so the 21/21 agreement is a code
 check, not new evidence [check `sign-lemmas-and-witnesses`].
5. **Theorem D reaches well beyond NINE** (D-exact sampling plus exact witnesses; not proofs of "every saddle"):
 - [check `sign-lemmas-and-witnesses` replacement; "some decoy fires at every 3-site saddle" and "M2E, M1F fire at all saddles" are withdrawn (W)]
 **3-site cycle** (100 random saddles, check `sign-lemmas-and-witnesses` sampler; 88 in study `sign-lemmas-and-witnesses`): some decoy satisfies the Theorem D conditions at
 99/100 (study: 88/88). There is an exact saddle where none does (check `sign-lemmas-and-witnesses`, `nsite3_nofire_saddle.json`). M2E and M1F
 have r0 > 0 at every sampled saddle and fire at 96/100; the rest fail W > 0, where the fold state has p1* < 0.
 M0E and M3F never fire. Exact Hopf witness: decoy on M0 (transversal, check `sign-lemmas-and-witnesses`).
 - **Markevich (BIOMD0000000026), all rate constants** (42 random saddles): every saddle fires. Mp_MAPKK, Mp_MKP3
 and **M_MKP3 (the dead-end complex)** fire at all 42. Exact witness: decoy on Mpp.
 - **Markevich at the published constants:**
 - exact rational steady states on a grid of free (M, MAPKK, MKP3): 3,610 states, 688 saddles, all 688 fire;
 Mp_MAPKK, Mp_MKP3 and M_MKP3 fire at all 688;
 - exact Hopf witness with an inert binder on **M_MKP3**: simple imaginary pair at `w = 1/1000`, the rest
 Hurwitz-stable, Q1 identity exact. check `markevich-no-hopf` proved the published model itself has no Hopf at any totals, so a decoy
 on the dead-end complex creates one;
 - exact in the free variables (one implementation, D-exact): `r0 > 0` at **every** positive steady state of the
 published model for X = M_MKP3, Mp_MAPKK and Mp_MKP3 (19, 18, 16 terms, none negative);
 - the remaining condition `W > 0` at every saddle has **no** certificate: LP multipliers up to degree 7 come
 close but do not reach it (best slack −0.032).
 - [check `sign-lemmas-and-witnesses` replacement] **Census.** Of the 32 stored two-point witnesses, 31 are checkable (BIOMD0000000880 has a
 k-length mismatch). 30 have a point with p0 < 0. Of these, 22 have no conservation law, so Theorem D does not
 apply, and 8 have one (BIOMD 26, 28, 30, 46, 539, 646, 870, 871). All 8 fire, each with an exact decoy Hopf
 witness (simple pair, rest Hurwitz-stable, Q1 exact, Re dλ/dα < 0; study `sign-lemmas-and-witnesses` and check `sign-lemmas-and-witnesses` independently).
 BIOMD0000000035 has conservation laws but no stored point with p0 < 0.
 - [check `sign-lemmas-and-witnesses`] Markevich published, decoy on M_MKP3: transversality (Re dλ/dα < 0) checked by check `sign-lemmas-and-witnesses`. Published Markevich:
 r0 > 0 and W > 0 at all 309 saddles among 1,500 wider random states (consistent; not a proof of W > 0).
 `beyond/thmD.py exact_witness` now checks transversality exactly .

## What the kernel checks, and what is argued by hand

| item | kernel (A) | by hand / outside the kernel |
|---|---|---|
| a5, a6 of NINE from the 8 reactions | Cauchy–Binet sum (`coeffF`) equals the literal | principal-minor expansion + Cauchy–Binet; convex parameters cover every positive steady state |
| clamp, never-ME/MppF, a6-negatives (NINE) | yes, on `coeffF NINE 6` | reading "a6\|h_X=0 > 0" as "clamped determinant > 0" (Q1) |
| Lemma A5 (NINE) | identity via Kronecker + P positive | Kronecker injectivity (degree box and digit bound are checked in the kernel) |
| same for NINE_R | yes, on the literal; [check `sign-lemmas-and-witnesses`] and on `coeffF NINE_R 6` (kernel-computed from reactions) | [check `sign-lemmas-and-witnesses`] literal = a6(NINE_R) kernel-checked (`checks/sign-lemmas-and-witnesses/lean_chain`) and exact symbolic expansion |
| 14 witnesses | char poly identity at n+1 points, conservation laws, Hurwitz, r_X, transversality number | Routh–Hurwitz; implicit function theorem; Q1's ∂F/∂α = λ r_X; "c zero roots = conservation laws" uses the rank bound checked |
| Theorem D algebra itself | not formalised | 3-line proof (THEOREM.md); its use here is in exact arithmetic |
| BT coefficients, l1 | — | D-exact (a, b) and 50-digit (l1); one implementation each, plus `bt_check2.py` for b and sign(ab) |

## Kill tests (written before the runs) and outcomes

| id | test | outcome |
|---|---|---|
| KH1 | kernel's `coeffF NINE 6` equals the Python Cauchy–Binet literal, which equals sympy Berkowitz (NINE); NINE_R literal vs exact numeric char poly at 40 points | passed (a5, a6) |
| KH2 | forged certificates (changed coefficient, wrong species, wrong multiplier, too few bits, too small box, mutated network) | all 7 refused; flip rejected |
| KH3 | full witness check fails if the frequency, G, R, a concentration, a conservation vector or the transversality sign is changed | all 8 refused; flip rejected |
| KH4 | study `decoy-criterion`'s 14 witnesses pass the stronger check | 14 of 14 |
| KH5 | BT example: double zero, `a ≠ 0`, `b ≠ 0`; otherwise "BT" is wrong | passed, exact |
| KH6 | sign(l1) near BT must match sign(ab) | 21 of 21 (after shrinking w; one point needed w/100) |
| KH7 | Theorem D on NINE through the general tool reproduces study `decoy-criterion`'s species pattern | passed (MpE/MpF always, ME/MppF never) |
| KH8 | Theorem D applied blindly to other networks: if "every saddle fires" is NINE-specific, it should fail elsewhere | it did not fail on 3-site, Markevich or the 8 census models with a conservation law; it fails only where `W < 0` (2 pairs, 3-site) |
| KH9 | an LP certificate for W > 0 at every saddle of published Markevich | **failed** up to degree 7 |

## Not done

- No independent check; no literature search (BT points in futile cycles, decoy-induced oscillation).
- NINE_R Lemma A5 certificate; Lean for the Theorem D algebra; BT coefficients in Lean.
- `l1` is one implementation (50-digit mpmath); the BT survey uses random rational states, not a proof.
- Markevich published-constants "every saddle" is grid evidence; only `r0 > 0` is exact.
- Census models without conservation laws: Theorem D is silent there.
- The 3-site and BioModels results are samples and single exact witnesses per network.

## Files

- `cb.py`: Cauchy–Binet coefficients.
- `ids.py`: identity checks, NINE in 0.5 s and NINE_R in 1 s.
- `check_cb_sympy.py`: cross-check against Berkowitz; NINE passes, NINE_R did not finish.
- `check_cb_points.py`: exact random-point check for both networks, 3 s.
- `gen_signs.py`: generates `lean/*.lean`.
- `lean/`: `SignLib`, `Nets`, `NineLits`, `NineCerts`, `NineA6`, `NineA5`, `NineSigns`, `NineRSigns*`, `Forge`, `Flip`,
 `Audit`. Build with `build_seq.sh`, about 2 min, peak 3.7 GB, one process at a time.
- `witness/`: `WitLib.lean`, `gen_wit.py`, 14 `Wit_*.lean`, `WForge.lean`, `WFlip.lean`, `WAudit.lean`.
 `build_wit.sh` takes about 2 min and also checks that the generator reproduces each file byte for byte.
- `bt/`:
 - `bt.py`: exact BT coefficients.
 - `bt_check2.py`: second implementation.
 - `hopf_l1.py`: l1 along the Hopf curve.
 - `sim_bt.py`: simulation; `sim_bt_1_100.json`.
 - `bt_survey.py`: `bt_survey_NINE_1.json`, `bt_survey_NINE_R_2.json`.
- `beyond/`:
 - `thmD.py`: general Theorem D tester; `thmD_*.json`.
 - `pub26.py`: published Markevich; `pub26.json`.
 - `census_witness.py`: `census_witness.json`.
 - `mk_exact.py`, `mk_cert.py`: exact r0 / W in free variables, and the failed LP.
- `ci.sh`: under 3 min.

## Proposed CLAIMS.md rows (not applied)

| claim | status |
|---|---|
| NINE: a6\|h_MpE=0, a6\|h_MpF=0 positive; never-ME/MppF identities; a6 negatives contain h_MpE·h_MpF | A (from the reactions; Cauchy–Binet by hand) |
| NINE Lemma A5 certificate | A (Kronecker injectivity by hand) |
| NINE_R: same sign statements | A on the literal + B for the literal |
| 14 witnesses: simple ±iw, rest Hurwitz-stable, transversal (Re dλ/dα < 0) | A (Routh–Hurwitz, IFT, Q1 by hand) |
| double-zero example is a nondegenerate BT point (ab < 0), supercritical Hopf nearby, stable cycle | D-exact (a, b: two implementations), D (l1, simulation) |
| BT type varies: ab < 0 at 4/21, ab > 0 at 17/21 random BT points | D-exact |
| Theorem D fires at every sampled saddle: 3-site (88), Markevich all rates (42), published (688) | D-exact (sampling) |
| published Markevich: r0 > 0 for decoys on M_MKP3, Mp_MAPKK, Mp_MKP3 at every positive steady state | D-exact (one implementation) |
| published Markevich + inert binder on M_MKP3: exact Hopf witness | D-exact |
| 8 census switches with a conservation law: exact decoy Hopf witness at the census saddle | D-exact |
