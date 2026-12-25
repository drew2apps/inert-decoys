# check `markevich-no-hopf` independent check: study `markevich-rebinding` (Markevich 2004, BIOMD0000000026, M–MKP3 rebinding and oscillation)

Read-only on `results/markevich-rebinding/`. All code here is my own; none of
the study's code is imported. 1 core, every job < 10 min, `python3 -I`.

**Model source.** EBI BioModels could not be reached: the run proxy blocks `www.ebi.ac.uk`. I parsed an SBML copy
of BIOMD0000000026 from a local cache (sha256 68ebc764…). That is
not the file behind `data/extraction.json` (sha256 fff41afe…). My parser reads species, reactions and parameters
straight from the SBML (`rmodel.py`). `sbml_vs_extraction.py` checks that all 11 species, 16 mass-action reactions,
the stoichiometry and the constants are identical to `extraction.json`.

**Units.** SBML substance is nmol (mole, scale −9), compartment `uVol` = 1 (L), time is the SBML default (s). So
concentrations are in nM, first-order constants in s⁻¹ and second-order constants in nM⁻¹ s⁻¹, which matches
Markevich Table 1 (k1 = 0.02 nM⁻¹s⁻¹, …, h6 = 0.086 s⁻¹, h₋6 = 0.0011 nM⁻¹s⁻¹, Kd = 78.2 nM). No conversion error.
One cosmetic issue: the v3c rate law omits `uVol`. It has no effect because uVol = 1.

**Parametrisation (checked).** From the complex balances plus the two flux balances k2·ME = h5·MpF and
k4·MpE = h2·MppF, every positive steady state is a rational function of the free (M, MAPKK, MKP3). Conversely, every
positive triple gives a positive steady state (exact residual 0, `symb.py`/`exact.py`). Since rank N = 8, this is a
bijection R₊³ → {positive steady states}, so scanning "every total" is the same as scanning free (M, E, F) ∈ R₊³. The
study's map is correct. Its statement that the 10⁻²–10⁵ nM box "covers all totals" is wrong as worded, because a box
is not R₊³. The exact result below makes this moot.

## Main new results from this review (exact, D-exact)

Substituting M = m·f² makes every steady-state species a polynomial with positive coefficients in (m, e = MAPKK,
f = MKP3). I built the class Jacobian (eliminating M, MAPKK, MKP3 through the conservation laws), its characteristic
polynomial (Berkowitz) and the Hurwitz determinants H1…H8 in exact rational arithmetic (python-flint). Cross-checks:
the symbolic char-poly coefficients match numpy eigenvalues at random points to 4e-10 (`validate.py`), and the reduced
Jacobian matches the orthonormal-class Jacobian to 4e-11.

* **E1. Published constants.** H1…H7 have only positive coefficients (6/39/175/557/1257/2368/3808 terms, none
 negative). Only H8 = a8·H7 has negative terms. By Routh–Hurwitz, every positive steady state, for every total, has
 at most one eigenvalue in the closed right half-plane, and that eigenvalue is real. So there is no unstable focus,
 no complex pair on the imaginary axis and no Hopf point anywhere.
* **E2. Published constants with h₋6 (M+MKP3 → M_MKP3) symbolic.** H1…H7 still have only positive coefficients, as
 polynomials in (m, e, f, h₋6) (H7: 22,659 terms). The same conclusion therefore holds for every rebinding on-rate
 h₋6 ≥ 0, that is every Kd in (0, ∞], with the other 15 constants published. With h₋3 symbolic too, H1…H6 are
 positive; H7 ran out of memory (not completed).
* **E3. E2's fitted points A (`cert_pubtotals_026`) and B (`cert_near_026`) with h₋6 = 0.** H1…H7 have only positive
 coefficients at both points. So neither has an unstable focus or Hopf point for any total. Constants are rounded to
 15 significant digits (`kpts.py`). At the fitted values, H5–H7 have negative terms, as they must.
* **E4. Affine in rebinding strength.** At fixed (m, e, f), every char-poly coefficient has degree ≤ 1 in h₋6 (exact).

Of the other single deletions at A/B (k₋1, k₋3, h₋1, h₋3, h₋4), none gives an all-positive H1…H7 certificate. The
exception is B with h₋4 = 0, where H7 alone is positive (no Hopf point there).

## Methodological flaws found in the study's scans

1. **Float eigenvalues give false results in stiff regions.** Within ±3 decades of points A/B, 1% of states have
 |λ|max > 10¹³ (up to 10¹⁶). There, eigenvalues of order 1 are wrong by O(1). At published constants, my float
 screen (threshold relative to each eigenvalue) flags hundreds of "unstable foci", yet E1 proves there are none. I
 classified 15 of them exactly and all 15 are saddles or stable (`window.py`/`window.json` keep this artifact as a
 demonstration). The study's threshold of 10⁻⁹·|λ|max hides these false positives, but it can equally hide real
 foci. It also miscounts RHP eigenvalues: the study's stored "focus2" examples for B with k1 = 0 (k₋1 deleted) and
 for B at k15×0.3 have **3** RHP eigenvalues (a complex pair plus a real one) in exact arithmetic, not 2. I classify
 states exactly in `exact.py`: exact steady state, fmpq char-poly, Routh–Hurwitz sign count, then a Sturm count of
 positive real roots.
2. **Biased sample in `scan.py`.** It keeps at most 50 examples per 20,000-state chunk, so `sim.py` picks its "closest
 to published totals" state from a biased list. That is the source of the false claim that "point A's oscillatory
 states lie at totals 10^0.7 or more from the published". I found an exactly confirmed unstable focus at A with
 totals (595.0, 49.35, 107.8) nM, which is 10^0.076 from (500, 50, 100) (`nearest.py`).
3. **Controls rest partly on float scans.** Exact-confirmed sampling (`controls_exact.py`, 60k states per case):
 * **A, k₋1 deleted (the study's "k1=0"):** 3 exact unstable foci. The study reports 0.
 * **B, k₋1 deleted:** 0. The study's 20 are all 3-RHP states.
 * **B, h₋4 deleted:** 0, which agrees with the study.
 * **Revert-one** (`revert_exact.py`): reverting h3 (the study's k9) at A leaves 32 exact unstable foci. The study
 says it kills oscillation. The other reverts it lists (k₋1, h1, h4, h6, h₋6 at both points; h3 at B) give no
 exact foci in my sampling either.
4. **"Near-published" is a misnomer.** Point A has h1 ×10^2.75, h₋6 ×10^2.44, k₋1 ×10^-1.53 and other changes; point
 B has changes up to 10^1.55. They should be called "E2's fitted Hopf points".

## Verdict per claim

**C1 (no oscillatory steady state at published constants for any totals, including Kd 7800 → 0.0008 nM).**
HELD and STRENGTHENED. Grid evidence becomes an exact statement (E1, E2), and the Kd range becomes every Kd. It
OVERCLAIMS where it says "the model does not oscillate": E1/E2 exclude unstable foci and Hopf points, not periodic
orbits that are not born from a steady-state instability (for example a homoclinic loop at the bistable saddle).
Replacement text:
> At the published constants, for every total concentration, every positive steady state of BIOMD0000000026 has at
> most one eigenvalue with non-negative real part, and that eigenvalue is real: Hurwitz determinants H1–H7 of the
> class Jacobian are polynomials with only positive coefficients in the steady-state coordinates. The same holds for
> every value of the M + MKP3 rebinding on-rate with the other constants published. So there is no Hopf bifurcation
> and no unstable focus; the published model is bistable (saddles), not oscillatory. Periodic orbits not born from a
> steady-state instability are not excluded.

**C2 (deleting M+MKP3→M_MKP3 removes all oscillatory states over every total at A and B; with it 174/396).**
HELD and STRENGTHENED to exact at A and B (E3, constants at 15 significant digits). "174/396" are float grid counts;
I exact-confirmed the stored examples (unstable foci). Add a caveat: this is specific to the two points. Over rate
space, reaction 15 is not necessary for a Hopf point. E2 certified a Hopf point in MIN-B = 0026 − {1,4,7,12,15}
(E2-4), and adding back the reverses 1, 4, 7, 12 preserves a nondegenerate Hopf point / hyperbolic periodic orbit
(Banaji 2018, inheritance; quoted). So 0026 with reaction 15 deleted oscillates for some constants. That orbit is
unstable (l1 = +0.0105 for MIN-B), so whether stable oscillation needs reaction 15 is still open. Item 4 of the
report ("evidence over rate space, not a theorem") should say the necessity claim is false over rate space.

**C3 (oscillation needs Kd ≈ 0.002–0.05 nM (A), 0.13–1.9 nM (B)).**
HELD (D) at 0.25-decade resolution, with every positive exactly confirmed (`window_exact.py`):
* **A:** unstable foci confirmed for Kd 0.0026–0.047 nM; none at 0.0015 or at ≥ 0.083 nM.
* **B:** confirmed for 0.185–1.85 nM; none at ≤ 0.104 or ≥ 3.3 nM.

This is conditional on the other 15 constants staying at A (or B), which are far from published. The fitted Kd sits
at the weak end of the window, as it should for a Hopf boundary point. "Oscillation needs tight rebinding" must carry
that condition. A sampling miss of a thin region is still possible.

**C4 (char. poly affine in rebinding strength; saddle → complex pair; study-D criterion not applicable).**
HELD. Affinity is exact (E4; it follows from a rank-one change). The RHP pattern 1 → 2 → 0 for w = 0 → 1 → 10⁸, with
det(−J) < 0 at w = 0 and > 0 at w = 1, holds at all 30 exactly confirmed foci (15 at A, 15 at B; `locus.py`). One
caveat: moving w at fixed free (M, E, F) changes the totals (M_MKP3 absorbs it), so this is a root locus, not a
bifurcation path at fixed totals. "Mechanism" should be worded that way.

**C5 (controls k10/k4/k7/k1/k12 and reverts).**
PARTLY WRONG; see flaw 3. The qualitative conclusion survives in a cleaner form:

| deletion | A | B |
|---|---|---|
| h₋6 (reaction 15) | none (proof, E3) | none (proof, E3) |
| k₋1 | foci remain | none found |
| h₋4 | foci remain | none found |
| k₋3, h₋1, h₋3 | foci remain | foci remain |

So h₋6 is the only one of the six reverse steps whose deletion removes oscillation at both points, and the only one
with a proof.

**Simulation.** CONFIRMED independently with my own rhs and Jacobian (BDF, rtol 1e-9). At A, totals
(852.4, 68.5, 151.3) nM, period 8.1 s, a class-preserving 1% perturbation of the focus converges to a cycle: Mpp
peak-to-peak 4.3843 nM, unchanged over 3,000–30,000 s (~3,300 periods), totals drift 2e-11. With h₋6 = 0 and the same
initial state it reaches a steady state (amplitude 0 after 3,000 s). Command: `python3 -I simcheck.py 30000` (about
2–8 min); CI runs it for 3,000 s.

## CLAIMS.md rows (proposed)
| claim | status | evidence | kills it |
|---|---|---|---|
| 0026, published constants: for all totals every positive steady state has ≤ 1 eigenvalue in closed RHP (real); no Hopf, no unstable focus | D-exact (check `markevich-no-hopf` computer algebra; B once independently re-run) | check `markevich-no-hopf` `symb.py` (H1–H7 positive coefficients) | an error in Hurwitz/Berkowitz code (cross-checked numerically, `validate.py`) |
| Same for every M+MKP3 rebinding on-rate h₋6 ≥ 0, other constants published | D-exact | `symb.py sym:h_6`, `ci_check.py` | same |
| At E2 points A, B (15 s.f.) with h₋6 = 0: no unstable focus / Hopf for any totals | D-exact | `symb_points.py` | same; rounding (re-run with exact cert rationals) |
| Kd window with others at A: 0.0026–0.047 nM; at B: 0.185–1.85 nM (positives exact-confirmed) | D | `window_exact.py` | a thin region between 0.25-decade steps |
| Char. poly affine in h₋6; RHP 1→2→0 along rebinding root locus at fixed free coordinates | D-exact (affine) / D (30 states) | `validate.py`, `locus.py` | — |
| Sustained cycle at A (p-p 4.384 nM, period 8.1 s); h₋6 = 0 settles | D | `simcheck.py` | — |
| Reaction 15 necessary for Hopf in 0026 over rate space | **W** (false: inheritance from MIN-B, E2-4 + Banaji 2018) | E2 `cert_DEL_1_4_7_12_15*` | failure of inheritance hypotheses |
| "Point A oscillatory states lie ≥ 10^0.7 from published totals" | **W** | `nearest.py` (focus at 10^0.076) | — |
| Study's control counts (A k1=0: 0; B k1=0: 20; revert k9 kills at A) | **W** (float/threshold artefacts) | `controls_exact.py`, `revert_exact.py` | — |
| check `no-hopf-irreversible-lean-and-dead-end` lead "published Kd 78 nM is in the Hopf window" | W (agree with study) | E2, window | — |

## CI
`python3 -I ci_check.py` takes 154 s on 1 core. It runs:
* the SBML-vs-extraction check;
* exact H1–H7 positivity at published constants, with h₋6 symbolic, and at A with h₋6 = 0;
* the symbolic-vs-numeric char-poly check and the affine check;
* the exact locus patterns;
* a 3,000 s simulation;
* the exact-confirmed controls.

Longer runs: `symb_points.py` (A and B, ~5 min), `symb_controls.py A|B` (~4–5 min each), `window_exact.py` (~1 min),
`revert_exact.py` (~20 s), `nearest.py` (3 s), `simcheck.py 30000`. Environment variables: `R23_SBML` (SBML path),
`R23_E2` (E2 certificate dir), `R23_EXTR` (extraction.json).

## Prior art (searched 2026-12-18; abstracts or pages read as noted)
* **Hurwitz-positivity method.** Proving absence of Hopf points by showing Hurwitz determinants (in steady-state or
 convex coordinates) have only positive monomials is standard. It was used by
 [Conradi, Feliu & Mincheva 2020, MBE 17:494](https://arxiv.org/pdf/1905.08129) for reduced sequential distributive
 double phosphorylation, and by Obatake, Shiu, Tang & Torres 2019 (J Math Biol 79:1515; Newton polytopes of Hurwitz
 determinants). E1–E3 apply that method to this model. I found no paper that applies it to BIOMD0000000026 or proves
 "no Hopf at Markevich's constants for any totals".
* **Open question for the plain cycle.** Whether the plain sequential distributive dual cycle (irreversible product
 release) has Hopf points is still stated as open. [Feliu & Kaihnsa 2024, arXiv 2405.16179](https://arxiv.org/pdf/2405.16179)
 conjectures (Conj. 3.1) that removing reverse reactions in Michaelis–Menten motifs does not change whether a network
 has Hopf points. Reaction 15 is such a reverse step. The network-level fact above (Hopf persists with 15 deleted,
 via MIN-B) agrees with that conjecture. The point-level necessity (E3) is a statement about particular constants
 and does not contradict it.
* **Oscillation in related mechanisms.**
 * Processive or mixed mechanisms oscillate: Suwanmajo & Krishnan 2015; Conradi, Mincheva & Shiu 2019
 ([arXiv 1809.02886](https://arxiv.org/pdf/1809.02886)); Rubinstein et al. 2016 (MBoC, PMC4945148).
 * Cyclic distributive double phosphorylation oscillates when catalytic constants satisfy an inequality: Conradi et
 al., J Math Biol 2024 ([s00285-024-02114-8](https://link.springer.com/10.1007/s00285-024-02114-8),
 [arXiv 2308.08524](https://arxiv.org/abs/2308.08524)).
 * [Qiao et al. 2007, PLoS Comput Biol 3:e184](https://pmc.ncbi.nlm.nih.gov/articles/PMC1994985) found a large
 region of oscillations in the Huang–Ferrell cascade and traced it to single-stage bistability. That is a cascade
 mechanism, but conceptually close to C4's "bistability saddle → focus".
 * Hell & Rendall 2016 ([arXiv 1509.02667](https://export.arxiv.org/pdf/1509.02667)) proved periodic solutions in
 (truncated) Huang–Ferrell.
 * Chickarmane et al. 2007 and Kholodenko 2000 get oscillation from added feedback (abstracts only, per the study;
 not re-read).
* **Errami et al. 2015** ([J Comput Phys 291:279](https://pure.mpg.de/pubman/item/item_2111778_10/component/file_2111779/YJCPH_5760.pdf))
 does not analyse BIOMD0000000026; it cites Markevich only for bistability.
* **Not read:** Ortega et al. 2006 (processivity/rebinding) and the Markevich supplement.

An attribution of oscillation in the Markevich elementary model to M–MKP3 rebinding was not found in the sources
read. Coverage is about 8 searches and fetches, so a specialist check is still advised.

## Files (all in checks/markevich-no-hopf/)
* Model and checks: `rmodel.py` (SBML parser, model, Jacobian), `sbml_vs_extraction.py`, `symb.py` (exact
 Hurwitz), `validate.py`, `exact.py` (exact per-state classifier), `kpts.py`.
* Point A/B runs: `symb_points.py`/`.json`, `symb_controls.py`/`_A.json`/`_B.json`, `window_exact.py`/`.json`,
 `controls_exact.py`/`.json`, `revert_exact.py`/`.json`, `locus.py`/`.json`, `nearest.py`/`.json`.
* `simcheck.py`, `ci_check.py`.
* `window.py`/`.json`: float artefact demonstration, not evidence.
* `symb_h6h3.log`: the incomplete H7 run with both rebindings symbolic.
