# check `index-theorem`: independent check of study `index-theorem` ("which switches can one slow decoy tip into oscillation?")

Read-only on the study
(`./results/index-theorem/`). Everything here was recomputed with check `index-theorem`'s own code:
`checklib.py`, which uses Fractions, its own Faddeev–LeVerrier charpoly, its own Routh counts, sympy root isolation for
the second-quadrant decision, and reaction-level realisation of the binder. It does not use flint for the decisions
and does not use the study's or check `stable-core-firing`'s code. The one exception is the Markevich model input (see M). No `.pkl` was
loaded. One core was used, and every job ran in under 10 minutes.

## Verdict summary

| item | verdict |
|---|---|
| N Theorem N | **HOLDS** (written proof, re-derived). Fix one typo in the proof. The "sharper" form is equivalent by parity, so it is not stronger. 0 violations in 51,000 exact random states (c = 1, 2, 3) |
| R Lemma R | **HOLDS** (C). Replace the "perturb the path" sentence with a local-constancy argument (text below) |
| G Theorem G | **HOLDS** (C). "Low-frequency Hopf curve" should read "low-frequency imaginary-pair curve" |
| K Lemma K | identity **HOLDS** (C, exact 300/300). The "iff" corollary is **FALSE as worded**: check `index-theorem` found an exact counterexample. Restrict it to regular networks with l ≥ 0 |
| CEX 3-species no-fire saddle | **HOLDS**, upgraded to **C**: a closed-form proof is given below. Rates are listed |
| 3-site (check `sign-lemmas-and-witnesses`'s saddle) | **HOLDS** (now B). E and M1F fire, transversal, rest stable. The study's explanation "because the 3-site core is not Hopf-free" is a mis-attribution |
| Markevich, 3 decoys | **HOLDS**, now **B + C**: certificates independently recomputed, identical term counts, and the parametrisation was proved complete |
| Census, 35 pairs | **HOLDS** (now B): 35 fire, 34 forced plus 1 extra (046 coIII), all 35 transversal with the rest stable |
| Binder formulas, 9–97 % | formulas **HOLD** (C). Numbers reproduced (9.11 %–96.73 %, median 67.10 %, D). Add that the bound is approached only as kon → 0 (free decoy → ∞) as well as ω → 0 |
| Prior art | Theorem N does **not** follow directly from Blokhuis–Stadler–Vassena 2025. Only its \|ΔnR\| ≥ 2 and p0r0 > 0 cases follow from their kind of homotopy, and the index-1 saddle case (the useful one) needs the second-quadrant argument. Gedeon–Sontag 2007 is mechanism-level prior art |

## N — Theorem N

**Restated with every hypothesis.** Mass-action network, positive steady state, c ≥ 1 conservation laws.
p is the reduced charpoly of J (degree d = n − c, monic). X lies in the support of some law, and r_X (X's row and
column deleted) has exactly c − 1 zero roots, so the reduced r has degree d and r0 ≠ 0. Neither p nor r has a root
on iℝ (0 included). Claim: if no α, β > 0 give ±iω (ω > 0) for (λ+β)p + αr, then nR(r) − nR(p) ∈ {0, 1}, with 0
exactly when p0r0 > 0.

**Re-derivation.**
- Q2: ±iω is a root iff p(iω)/r(iω) = −α/(iω+β). For fixed ω > 0 this map is a bijection of (α, β) ∈ ℝ₊² onto
 the open second quadrant. The full-to-reduced cancellation λ^c/(λ·λ^(c−1)) is correct.
- For monic q of degree d with no root on iℝ, each root contributes arg(iω − λ_j): +π/2 for Re λ_j < 0 and −π/2
 for Re λ_j > 0 over ω ∈ (0, ∞). So Δarg q = (π/2)(d − 2nR). Equal degrees give Δarg Φ = π(nR(r) − nR(p)).
- Endpoints: Φ(0) = p0/r0 is real and nonzero. Φ(iω) → 1 because both polynomials are monic of degree d.
- Quadrant argument. The forbidden set is (π/2, π) + 2πℤ.
 - From θ(0) = π, θ stays in [π, 5π/2] and must end at 2π, so the change is π.
 - From θ(0) = 0, θ stays in **[−π, π/2]**, not the [−3π/2, π/2] that the study wrote (part of that interval is
 forbidden). It ends at 0, so the change is 0.
 - The conclusion is unaffected.
- The "sharper" statement adds nothing. sign p0 = (−1)^nR(p) and sign r0 = (−1)^nR(r), so the parity of
 nR(r) − nR(p) is already fixed by sign(p0r0). State it as an equivalent form.

**Exact tests** (`t_N.py`, own random conservative networks with 3–5 species and molecularity ≤ 2, autocatalytic
bias; seeds 2 and 3):
- Coverage: 50,845 states, 174,745 (state, X) pairs, c ∈ {1, 2, 3}, nP ∈ {0, 1, 2}, dR ∈ {−2, …, +2}.
- **0 violations.** Every forced pair fired: dR ∈ {−2, −1, +2} with the "wrong" parity case included.
- The binder was realised from reactions for 364 firing pairs: Q1 (reduced χ_ext = (λ+β)p + αr) and
 (λ²+ω²) | χ_ext hold exactly in all 364.

*Replacement text (proof, second bullet):* "If θ(0) = 0, θ stays in [−π, π/2] and ends at 0, so the change is 0."
*Add:* "By parity the two cases are equivalent to: no fire ⇒ nR(r) − nR(p) ∈ {0, 1}."

## R/G — Lemma R and Theorem G

**Definition (restated).** Regular means three things, for all rate constants:
1. no nonzero purely imaginary eigenvalue of the reduced Jacobian at any positive steady state (that is how
 "Hopf-free" must be read);
2. p0 = 0 ⇒ p1 > 0 at every positive steady state;
3. some positive steady state is stable.

**Non-vacuous.** NINE is Hopf-free by CLAIMS.md 51/57 (C), satisfies A5 (Lean), and is bistable. NINE_R is Hopf-free
by CLAIMS.md 57 (C) and satisfies A5 (B). Both are regular.

**Lemma R proof check.**
- The convex parameter set is connected: orthant × relative interior of the flux cone. It must be non-empty, which
 is implicit.
- The "higher-order contact can be removed by perturbing the path" sentence is unnecessary and vague. Use this
 instead. *Replacement:* "At a point with p0 = 0, p1 > 0 makes 0 a simple root. Nearby it is the unique root near
 the axis, it is real, and its sign is −sign p0. All other roots stay off iℝ (Hopf-free). So nR = (locally
 constant) + [p0 < 0] near every point, and I = nR − [p0 < 0] is locally constant. A locally constant function on a
 connected set is constant."
- Folds of higher codimension (p0 = p1 = 0) are excluded by clause 2. The boundary is not involved.

**Theorem G proof check.**
- p_s = r + s(p − r) holds because the coefficients are affine in h_X and p|_(h_X=0) = r in reduced form.
- For small s, p0(s) > 0, so nR(p_s) = 0. The roots of r are limits of the roots of p_s, so they lie in the closed
 LHP. With no root of r on iℝ, nR(r) = 0, and Theorem N with ΔnR = −1 gives firing.
- W = (r0 − p0)p1* with p1* > 0 by clause 2.
- All correct. Clause 1 for all rates is genuinely needed, because the s-scaling changes the rate constants.

**Wording.** Item 2 and the Theorem G statement say "low-frequency Hopf curve". earlier Q4 proves imaginary pairs only.
*Replace with* "low-frequency imaginary-pair curve".

**Tests** (`t_RK.py`, exact).
- NINE: 400 states, nR(p) = [p0 < 0] at all 400 (112 saddles). All 420 (saddle, r0 > 0) pairs fire and have W > 0.
- NINE_R: 400 states, 104 saddles, 392/392 pairs fire with W > 0.

**Item 3 reading.** In a regular network, r0 < 0 at a saddle forces nR(r) = 1 by the same limit argument. So for a
regular network, "forced" ⇔ r0 > 0. This rescues K's corollary there (below).

## K — Lemma K

**Restated.** c = 1, p0 ≠ 0, l is the law, k spans ker J.
- adj J = κ k lᵀ.
- p0 = (−1)^(n−1) tr adj J.
- r0_X = (−1)^(n−1) adj(J)_XX.
- Hence r0_X/p0 = l_X k_X/(l·k), and dx/dT = k/(l·k).

check `index-theorem` re-derived each step. Note that r0 here is the *unstripped* constant term, which is 0 when l_X = 0. The
identity holds exactly in 300/300 random one-law states (`t_RK.py`).

**The corollary is false as worded.** The study says: "at a saddle, the forced route exists for some X iff k is not
sign-definite on the law's support."

*Counterexample* (`t_Kcex.py`, `Kforced.json[1]`):
- Network: S0..earlier, law S0+…+earlier. Reactions: S1+earlier→2S2, S0+S1→S1+earlier, S1+earlier→S0+S1, S1+earlier→2S1, 2S2→S0+earlier, 2S1→S1+earlier,
 earlier+earlier→2S4, S0+earlier→earlier+earlier, S0+S1→2S2.
- Rate constants: 971/57, 433/19, 11741/35264, 1051/1026, 7/14848, 9, 1/2592, 8/513, 160/19.
- At x = (1/4, 1/24, 16, 9/2, 1/8): nR(p) = 1 and k = (2, 1/3, 128, 36, 1) > 0.
- Yet r_S4 has nR = 3, so Theorem N forces firing, and the earlier decoy fires: exact pair, Q1 and divisibility
 confirmed, rest not stable.
- So a sign-definite k does not prevent a decoy firing (forced or not) at a saddle.

*Replacement:* "For one law with l ≥ 0: some X in supp l has p0 r0_X < 0 iff k has strictly mixed signs on supp l.
At an index-1 saddle, p0r0 < 0 is necessary for the ΔnR = −1 route but not sufficient (nR(r) = 2 is possible).
Theorem N can also force firing with p0r0 > 0 (ΔnR = +2), even when k > 0 (exact example check `index-theorem`). In a regular one-law
network (l ≥ 0), forced at a saddle ⇔ r0 > 0 ⇔ k_X opposite in sign to l·k."

Also say "l ≥ 0". For a law with mixed signs the "sign-definite" criterion is meaningless.

## CEX — the 3-species network

**Rebuilt from scratch** (`t_cex.py`).
- Network: 2S0→S0+earlier, 2S1→S0+S1, S0+S1→2S0, S0+S1→2S1, earlier→S1, S1+earlier→2S0. Mass action.
- **Rate constants (all positive):** k = (203/45056, 2877/4180, 3/55, 17/38, 7/128, 126/11). These come from the
 study's x = (8, 1/12, 2/7) and v = (203/704, 959/200640, 2/55, 17/57, 1/64, 3/11).
- rank N = 2. The left kernel is spanned by (1, 1, 1), so S0+S1+earlier is the only law.
- Siphons, enumerated: only {S0, S1, earlier}. Setting any coordinate to 0 forces all to 0, so the only boundary steady
 state is the origin.
- Class T = 8 + 1/12 + 2/7.
 - The lex Gröbner basis is in shape position with a quartic in s2. Its roots are 0.00377, 0.28571, 1.69822 and
 38.887, and the last gives s0 + s1 < 0.
 - So there are exactly **three positive steady states**: stable, saddle (reduced p = λ² + 1.359λ − 2.819), stable.
 - ker J > 0 at the saddle.
- **No decoy fires, at any ω** (own exact decision).
- **Closed-form proof (written proof).** For d = 2: Re(p(iω)·conj r(iω)) = (p0 − ω²)(r0 − ω²) + p1r1ω². At the saddle
 p0 = −3185693149/1130004480 < 0 and p1 = 1090609/802560 > 0. For each X, r0 < 0 and r1 > 0:
 - S0: r = λ² + (167747/133760)λ − 31756333/11770880
 - S1: r = λ² + (894097/802560)λ − 35969773/1130004480
 - earlier: r = λ² + (280639/802560)λ − 2106571/23541760

 Then both factors are negative for every ω ≥ 0, so Re Φ > 0 and Φ never enters the second quadrant.
- **CLAIMS.md: C** (closed form on exact numbers) **+ B** (study flint, study/check `stable-core-firing` Sturm, check `index-theorem` sympy).

## 3-site cycle (check `sign-lemmas-and-witnesses` "no-fire" saddle)

Own network build and decision (`t_nsite.py`) at check `sign-lemmas-and-witnesses`'s exact point:
- nR(p) = 1.
- E: nR(r) = 0, fires at ω = 7/3. Q1 holds, (λ²+ω²) divides, the rest is Routh-stable, Re dλ/dα = −0.283.
- M1F: nR(r) = 0, fires at ω = 13/12, rest stable, Re dλ/dα = −0.0196.
- M1E fires, but the rest is unstable.
- M2E has r0 > 0 and nR(r) = 2, and does not fire.
- All others: nR(r) = 1, no fire.
- This agrees with the study. **status: B** (study + check `index-theorem`).

Two corrections:
- check `sign-lemmas-and-witnesses`'s JSON note ("no species has r0 > 0 and W > 0") remains true. Only check `sign-lemmas-and-witnesses`'s sentence "no species fires" is
 withdrawn.
- The study's "because the 3-site core is not Hopf-free" mis-attributes the cause. W < 0 means the fold state
 s* has p1* < 0 (Theorem D). That violates the *fold clause* of regularity directly, whatever the Hopf points do.
 *Replace with* "Only the Theorem D route fails (W < 0: the fold state reached by scaling x_X has p1* < 0)."

## M — Markevich, published constants

**What is certified, restated.** For every positive steady state at the published constants (any totals):
- r_X is Hurwitz for X ∈ {M_MKP3, Mp_MAPKK, Mp_MKP3}: all 9 coefficients and H1..H7 of r_X are polynomials in
 (m, e, f) with no negative terms, and H8 = r0·H7;
- the core's H1..H7 > 0, so at p0 < 0 the Routh sequence has exactly one sign change and nR(p) = 1.

Theorem N1 then gives an **imaginary pair** (α, β > 0) at every saddle. This is **not** a Hopf certificate:
transversality and stability of the rest are not certified, as the study says.

**Recheck** (`t_mk.py`).
- Shared input: check `markevich-no-hopf`'s SBML reader and constants.
- Own steps:
 - check `index-theorem` proved the (M, MAPKK, MKP3) chart complete. With those three fixed, the steady-state equations are linear
 in the other 8 species, with rank 8 and a unique solution, which matches check `markevich-no-hopf`'s monomial formulas.
 - Own Jacobian.
 - Faddeev–LeVerrier charpoly over Q[m, e, f].
 - Hurwitz determinants by memoised Laplace expansion (no Bareiss).
- Result: the term counts are identical to the study's for all four polynomial sets (e.g. M_MKP3 H7 has 3759
 terms, 0 negative; core H7 has 3808 terms, 0 negative; core p1, p0 have 2 and 6 negative terms).
- **status: B** (two implementations) **+ C** (Theorem N). Mp_MKP3_dep is not certified: its H7 has 134 negative
 terms. The census fires it at the witness only.

## Census and binder

**Census** (`t_census.py`, own build from `extraction.json` ν/α).
- 8 saddles, each with nP = 1.
- 35 firing pairs: 34 forced plus 1 not forced (BIOMD0000000046/x/coIII).
- forced ∧ ¬fire: 0. All 35 satisfy Q1 and divisibility, have the rest Routh-stable, and have Re dλ/dα ≠ 0.
- **status: B.**
- All 35 pairs, coIII included, have p0r0 < 0, so ω → 0 lies in every firing set.

**Formulas.**
- From β = ω|ReΦ|/ImΦ and α = ImΦ(β²+ω²)/ω: α/β = |Φ|²/|ReΦ| and β/ω = |ReΦ|/ImΦ ✓.
- XZ/X = α/koff with koff = β − kon·x_X < β, so XZ/X > κ and the bound fraction is > κ/(1+κ) ✓.
- As ω → 0, Φ → p0/r0, so κ → |p0/r0| = 1/|dx_X/dε| ✓. **C.**

**Numbers.** inf bound fraction = 9.11 % (028/x2/M_MKP3_Y), max 96.73 % (871/x/p100_NIK), median 67.10 %. These
match the study. κ(ω) is non-decreasing on a 151-point log grid for all 35 (D).

*Add to item 8:* "The infimum needs both ω → 0 and kon → 0 (koff → β). Then the free decoy z = α/kon → ∞: the
binder must be far from saturation and present in excess."

## Prior art (5 searches; abstracts/HTML read, one PDF part-read)

- **Blokhuis, Stadler, Vassena, "Stoichiometric recipes for periodic oscillations in reaction networks", arXiv
 2508.15273 (2025).**
 - Setting: parameter-rich kinetics, not plain mass action (their Remarks 7.6–7.7). Conservation laws are allowed.
 - Their D-Hopf result: if a CS-matrix and a principal submatrix differ in Hurwitz stability, scaling one diagonal
 entry yields purely imaginary eigenvalues, provided the matrix stays invertible.
 - The analogue here is homotopy in α of (λ+β)p + αr, going from spec(p) ∪ {−β} to spec(r). That gives forcing when
 nR(p) ≠ nR(r) and p0r0 > 0 (no zero crossing possible), and when |ΔnR| ≥ 2.
 - It does **not** give the ΔnR = −1, p0r0 < 0 case. There the extended determinant βp0 + αr0 vanishes on a ray, so
 their invertibility hypothesis fails. That case is the index-1 saddle case (N1, Theorem G, Markevich, census),
 and the winding argument with the sign constraint α, β > 0 is what decides it.
 - Verdict: Theorem N does not follow from their results. The partial overlap (ΔnR ∉ {−1, 0, 1}) should be cited.
- **Vassena, "Mass action systems: two criteria for Hopf bifurcation without Hurwitz", arXiv 2402.18188.** It
 assumes N has full row rank (no conservation laws) and argues by the intermediate value theorem along h-paths. Same
 spirit as Lemma R's index argument, different setting. Cite.
- **Gedeon & Sontag, J. Differential Equations 239:273–295 (2007).** A bistable monotone system with slowly varying
 negative feedback gives relaxation oscillations. This is mechanism-level prior art for "slow decoy on a switch ⇒
 oscillation". Their tool is singular perturbation, not local spectra. Also Gedeon, SIAM J. Appl. Dyn. Syst. 9:84
 (2010). Cite with check `decoy-criterion`'s Suwanmajo–Krishnan and check `sign-lemmas-and-witnesses`'s Jayanthi–Del Vecchio.
- **Banaji (arXiv 1906.09070).** Adding reversible reactions with new species preserves existing oscillation. That
 is the converse direction, so cite but do not count it as overlap.
- No source found states Theorem N, Lemma R, Theorem G or Lemma K in this form. The search was short, so novelty is
 unestablished.

## CLAIMS.md rows (proposed)

| claim | status | evidence |
|---|---|---|
| Theorem N (one inert decoy; no fire ⇒ ΔnR ∈ {0,1}; proof typo fixed) | **C** (re-derived check `index-theorem`) + D (0/174,745 exact violations, check `index-theorem`) | `t_N.py` |
| Lemma R (regular ⇒ nR = [p0<0]), local-constancy proof | **C** | text above; `t_RK.py` |
| Theorem G (regular, saddle, r0 > 0 ⇒ fires; W > 0); "imaginary-pair curve" | **C** (on CLAIMS.md 51/57 + A5) | `t_RK.py` (812/812) |
| Lemma K identity r0_X/p0 = l_X k_X/(l·k) | **C** + D (300/300 exact) | `t_RK.py` |
| "forced at a saddle iff k not sign-definite" (general) | **W** → replacement restricted to regular networks, l ≥ 0 | `t_Kcex.py` |
| One-law saddle with k > 0 where a decoy is forced (ΔnR = +2) and fires | **D-exact** (check `index-theorem`) | `Kforced.json[1]` |
| 3-species switch, no boundary steady states, 3 positive steady states, saddle with no firing decoy at any ω | **C** (closed form) + **B** | `t_cex.py`, `cex_rebuild.json` |
| check `sign-lemmas-and-witnesses` 3-site saddle: E, M1F transversal, rest stable; M1E fires, rest unstable | **B** | `t_nsite.py` |
| Study's "Theorem D fails there because not Hopf-free" | **W** → "W < 0: fold state has p1* < 0" | — |
| Markevich published: every saddle, any totals, decoys on M_MKP3, Mp_MAPKK, Mp_MKP3 give an imaginary pair (not Hopf) | **B** (certificates, two implementations, check `markevich-no-hopf` input) + **C** | `t_mk.py`, `mk_*.json` |
| Census: 35 firing pairs at 8 saddles (34 forced + 046 coIII), all transversal, rest stable | **B** | `t_census.py` |
| α/β = \|Φ\|²/\|ReΦ\|, β/ω = \|ReΦ\|/ImΦ, bound fraction > κ/(1+κ), κ → \|p0/r0\| | **C** | — |
| Bound-fraction infimum 9.1–96.7 % (median 67.1 %); approached only as ω → 0 and kon → 0 | **D** | `census_recheck.json` |
| check `sign-lemmas-and-witnesses` "3-site: no species fires at this saddle" | **W** (check `sign-lemmas-and-witnesses`'s JSON statement about Theorem D conditions stands) | — |

## Smaller findings

- The study's `ci.log` is stale: it shows survey seed 1, but `ci.sh` runs seed 9. Rerun in a sandbox copy (input
 dirs symlinked, `-B`) it passes in 12 s, and everything except that table matches. Regenerate the log.
- Running `ci.sh` in place writes JSON into the study folder (census_full, nofire, mk_clamped, K2_*, survey_*).
 The outputs are deterministic, but CI should write to a scratch directory.
- Item 4's "Here k > 0" reads as an explanation. Given the K counterexample, say it is consistent with the absence
 of the ΔnR = −1 route, not a cause of no-fire.

## Files (all in checks/index-theorem/)

- Library: `checklib.py`.
- Test scripts: `t_N.py`, `t_RK.py`, `t_cex.py`, `t_nsite.py`, `t_mk.py`, `t_census.py`, `t_Kforced.py`,
 `t_Kcex.py`.
- Outputs:
 - `tN_seed{1,2,3,11}.json`, `RK.json`, `cex_rebuild.json`, `nsite3_recheck.json`, `mk_{core,M_MKP3,Mp_MAPKK,Mp_MKP3}.json`, `census_recheck.json`, `Kforced.json`
 - CI logs: `ci_*.log`.
- **CI:** `sh ci.sh` takes about 2 min 15 s on one core and prints `check `index-theorem` CI OK`.
