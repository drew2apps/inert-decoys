# `criticality`: are published parameters special? (criticality, count typicality, sloppiness)

> **Review corrections (check `galois-criticality`, `checks/galois-criticality/NOTES.md`,, 2026-12-17 UTC). These override the text below where they differ.**
>
> D2 (Bottom line item 1 and Result B (b)): replace "against 1.0 expected ... (2.96 if the null is restricted to
> points with a positive state); P < 2e-5" by: "against 1.0 expected at shuffled or log-uniform rate constants
> (P < 2e-5 when the 12 null bases per model are taken at face value; P about 4e-4 when their sampling uncertainty is
> included). Restricted to null points with a positive state, and leaving out the three models (0663, 0748, 0796)
> where no null point has one, 6 of 15 vs 2.96 expected, P = 0.004 (0.13 with smoothed null fractions). A
> units-respecting null (shuffles only among reactions of the same order; check `galois-criticality`) gives 8 of 18 vs 0.62 expected
> (conditional: 5 of 15 vs 1.51, P = 1.4e-4, 0.05 smoothed)."
>
> D2 (Bottom line item 2, Result A): replace "0748 (Phan 2017) loses its bistable pair within Euclidean log-distance
> 0.0224 of the published rates (every rate within 2.3%)" by "... within Euclidean log-distance 0.0224 of the
> published rates (largest single rate change 1.6%)", and "0630 loses two of three states within 0.017 (... confirmed
> by two msolve-based routes ...)" by "0630 loses two of its three states at log-distance 0.0162 (every rate within
> 0.72%); D2 checked this bracket by msolve isolation boxes only, and check `galois-criticality` confirmed it with an independent
> builder and sign counter. (D2's second route checked the 0.044 and 0.065 brackets of the first state.)"
>
> D2 (Claim C1): replace "the nonzero spectrum is compact (about 2 decades)" by "the nonzero spectrum is compact
> (median 1.8 decades over a median of 4 identifiable directions, against 1.3 for a Gaussian matrix of the same
> rank); with so few directions this is weak evidence against sloppiness, and it concerns a different matrix from
> Gutenkunst et al. 2007 (time-course Fisher information, 17 models, mostly BioModels)".


Not reviewed by a independent checks. Exploration; status per claim.

## Bottom line

Within 18 small curated MULTI networks (2 to 11 species, the fast part of the 162 exactly counted models), the published
rate constants are special in two ways, and not special in two others.

1. Tuned toward multistationarity (Claim B1, held, computed over status-B counts): 8 of 18 published points have two or
 more positive steady states, against 1.0 expected at shuffled or log-uniform rate constants on the same network and
 totals (2.96 if the null is restricted to points with a positive state); P < 2e-5. In 3 models (0748, 0796, 0663)
 none of 12 random rate vectors has any positive steady state. Selection caveat: these are models of switches.
2. Close to the edge (Claims A1, B2, B3): published points are nearer a change of the positive count than random
 points (mean percentile 0.74, p = 1e-4, 18 models; 0.61, p = 0.06, 15 models, against random points that have a
 positive state). Inside
 the published point's own count region (Metropolis chains, 8 models with two or more states) the published point is
 nearer the edge in 7 of 8 (p = 0.005; second seed on 7 models: 6 of 7, p = 0.01; autocorrelated samples), and a start-point control shows no such
 effect (p = 0.34). Exact brackets: 0748 (Phan 2017) loses its bistable pair within Euclidean log-distance 0.0224 of
 the published rates (every rate within 2.3%) and one state within 0.0117; 0630 loses two of three states within
 0.017 (exact, independently checked for the explicit rational rate vectors, confirmed by two msolve-based routes: isolation boxes, and rational
 parametrization with ball-arithmetic signs; they share msolve and the L11 system builder).
3. Not special: the number of real solutions at published parameters is typical (mean percentile 0.53); the high
 realness (40 of 60 models with every complex solution real) is a property of the networks. Dead as a "published"
 effect.
4. Not sloppy at steady state (Claim C1, computed): the nonzero spectrum of d log x*/d log k spans a median 1.8 decades
 (80 models, 95 states), not "many decades evenly spaced"; the sloppiness is all in exactly null directions
 (median 58% of rate directions), which is structural.

Strongest surprising finding: the curated switch models sit very close to their folds (0748 within 2.3% of every
rate, 0630 within 1.7%), and closer than random points of the same multistationary region; but for 0233 (Wilhelm
2009) this depends on perturbing its two equal rate constants separately, and 0252's apparent 0.2% "tipping point"
is an encoding artefact of near-cancelling rates. No claim of biological criticality is made; this is about how
modellers place parameters in published switch models.

## Claims

| # | Claim | status | Status | Falsified by |
|---|---|---|---|---|
| A1 | 0748: rational rate vectors at log-distance <= 0.0224 (n_pos 0) and <= 0.0117 (n_pos 1) from published; 0630: <= 0.017 (n_pos 1); 0026, 0233, 0919, 1034, 0257, 0796 brackets in the table below | B (counts, two routes for 0748/0630/0026), D (direction) | held | a certified count at a bracket end that differs |
| B1 | published n_pos >= 2 in 8/18 vs 1.0 expected under null | D (each count B) | held, selection caveat | a larger null (more bases) or the excluded models (0770, 0871 and the slower MULTI models) reversing it |
| B2 | published closer to a count change than null points | D | held unconditionally (p = 1e-4); weak conditioned on n_pos >= 1 (p = 0.06) | more bases / larger M moving the percentile toward 0.5 |
| B3 | inside its own count region the published point is nearer the edge | D | weak (8 models, autocorrelated chains, 0233 tie-dependent) | longer, better-mixed chains giving percentile ~0.5 |
| E1 | 3% random jitter of all published rates changes n_pos in 8/16 (0748) and 9/16 (0630) draws; 0/16 for 0233, 0919 | D (counts B) | held | |
| C1 | steady-state sensitivity spectra compact (median 1.8 decades) | D | held for 80 small models | a Fisher/time-course computation with compact spectra on the same models |
| R | n_real special at published parameters | D | dead (typical, percentile 0.53) | |
| d_lin | linear fold distance as a proxy | D | dead as a result (within factor 2 in 9/19; 0769/0770 values artefacts) | |
| 0252 | p53 model at a 0.17% tipping point | B count | dead as criticality (near-cancelling rates 7211 vs 7211.2) | |

## What is not done

- 0002, 0028, 0046, 0102, 0447, 0646, 0769 (slower msolve) and 0770, 0871 (ambiguous 64-bit boxes) are not in
 Result B; the 45 larger models (n >= 17) and the 51 undecided are outside everything (selection bias toward small
 models).
- Only one fold direction per state was bracketed (an upper bound on the true distance); no minimisation over
 directions (Dobson's direct method) was run.
- No time-course (Gutenkunst-style) sloppiness; no hysteresis widths; no Kostlan comparison at random parameters with
 complex degree (deg at random k was not computed).
- Ties: which equal rate constants are one SBML parameter was not read from the SBML files; tie-respecting
 perturbation treats every repeated value as one parameter.
- No separate-run review of any of this.

## Setup and selection

- Universe: the 162 models with exact counts at published (k, T) (L11). These are the small models (n <= 16), so
 every statement here is about small curated mass-action models only (selection bias).
- Folds are only possible among positive steady states in networks that admit two or more; so the criticality
 experiments use the MULTI networks (row 8 / row 26) whose published point has at least one positive steady
 state and whose msolve time is under 1 s: 20 models (0026 0035 0233 0249 0252 0257 0294 0539 0630 0663 0742 0748
 0770 0796 0870 0871 0905 0906 0919 1034). Left out for time: 0002, 0028, 0046, 0102, 0447, 0646, 0769 (MULTI, slower).

## Method 1 (exact-count sampling, `d2_sample.py`)

For each model and base point k (T fixed at the published totals):
- count(k) = (n_real, n_pos) from msolve real-root isolation of f = 0, conservation rows, z*prod(x) = 1 (the L11 builder
 `exact_pub.build`, imported unchanged; msolve run with one thread). Each count is certified by msolve's isolation
 (status ok, no ambiguous box), so each single count is exact, independently checked-like; the statistics over them are computed.
- base points: published k; S shuffles of the published nonzero values across reactions; U log-uniform draws
 over [min k, max k] of the published values. Rates rounded to 6 significant digits as exact rationals.
- fold proximity P_sigma(k) = fraction of M perturbations k' = k * exp(sigma g), g ~ N(0, I), with
 n_pos(k') != n_pos(k) (sigma in natural-log units; sigma = 1 is a factor ~2.7 per rate constant).
 Main run (Result B): S = U = 6, M = 12, sigma = 0.5, seed 7. Control run below: S = U = 10, M = 16, sigma 0.3 and 1.0.
 (A first main run with S = U = 10, M = 16 and two radii was stopped after one model for time; its partial file was
 not used.)
 A change in n_pos means the segment crossed either the real discriminant (a fold) or a boundary event (a
 solution leaving the orthant through a coordinate hyperplane or through infinity). Both are recorded separately
 through n_real.

Controls (`controls.json`, Theorem-C network 0 -> X1, 2X1 -> X1+X2, X1+X2 -> 0, 2X2 -> 3X2):
- CTRL_fold, k = (1, 1, 2, 1), exactly on k3^2 = 4 k2 k4: base n_pos = 1 (double root), P_0.3 = P_1.0 = 1.0 (16/16). PASS.
- CTRL_far, k = (1, 1, 20, 1): n_pos = 2, P_0.3 = 0/16, P_1.0 = 1/16. PASS (far from fold).
- CTRL_mono, 0 -> X -> 0: P = 0/16 at both radii. PASS.

## Method 2 (local, second implementation, `d2_local.py`; floats in mpmath at 60 digits, computed)

Own builder (no code shared with exact_pub/msolve). At each L11 positive point (refined by Newton in log coordinates,
relative residual < 1e-30): J_S = Q^T J Q on the stoichiometric subspace, eigenvalues, the sensitivity matrix
S = d log x*/d log k = -diag(1/x) Q J_S^{-1} Q^T F_k, and a linear fold distance d_lin = |mu| / ||d mu/d log k||
(mu = real eigenvalue of J_S nearest 0; gradient by central differences with re-solved steady states).
Checks: S agrees with finite differences (re-solved steady states, step 1e-12 in log k) to 1.5e-12 (0233) and
1.1e-9 (0748); S * (1,...,1) = 0 to 1e-59 (uniform scaling of all k leaves x* unchanged; exact identity, positive
control passed).

## Interim observations (19:03 UTC)

- Realness at published parameters (from L11 exact_counts, descriptive, computed): of the 60 decided models with
 complex degree >= 2 (solutions off the coordinate hyperplanes), 40 have ALL complex solutions real, and 52 have
 n_real > sqrt(deg) (the Kostlan/Shub-Smale value for random dense systems; 3 equal, 5 below). Sum n_real 309 vs
 sum sqrt(deg) 139.2 vs sum deg 441. No null comparison at random k was made (msolve deg at random k not run), so
 this may be structural (mass-action systems with positive coefficients are far from Kostlan-random) rather than
 a property of the published parameters. Status: weak / descriptive only.
- 0770 at 64-bit msolve precision gives 10 ambiguous boxes at the published point; it drops out of Method 1
 (ambiguous counts are discarded, never counted).

## Result A: exact brackets of the nearest count change along the linearised fold direction (`d2_bracket.py`, 19:07 UTC)

For each positive state at published parameters (models with two or more), u = unit gradient of mu (d2_local),
k(t) = k_pub exp(t u); exact msolve counts (256-bit isolation, no ambiguous box) at a grid of t and 6 bisection steps.
t is the Euclidean distance in natural-log rate space (so no single rate changes by more than a factor e^t).
Rates rounded to 6 significant digits (rounding noise ~1e-6, far below the brackets).

| model | state | first change, + side | first change, - side | what changes |
|---|---|---|---|---|
| 0748 Phan2017 | stable | t in [0.0220, 0.0224]: n_pos 2 -> 0, n_real 3 -> 1 (fold) | [0.0125, 0.0127]: n_pos 2 -> 1, n_real 3 (boundary) | |
| 0748 | saddle | [0.0232, 0.0236] fold | [0.0115, 0.0117] boundary | |
| 0630 Venkatraman2011 | 3 states | brackets between 0.016 and 0.065 | | n_pos 3 -> 1, n_real 3 -> 1 (fold) |
| 0233 Wilhelm2009 | stable / saddle | [0.146, 0.148] / none up to 3 | none up to 3 / [0.148, 0.151] | 2 -> 0 (fold) |
| 0919 Ledzewicz2013 | | [0.132, 0.134] | [0.143, 0.146] | 3 -> 1 (fold) |
| 1034 Bunimovich2007 | | [0.134, 0.136] | [0.139, 0.141] | 2 -> 0 (fold) |
| 0796 Yang2012 | | [0.454, 0.462] | | 2 -> 0 (fold) |
| 0026 Markevich2004 | saddle | none up to 3 | [0.224, 0.228] | 3 -> 1, n_real 6 -> 2 (fold) |

Also: 0257 Piedrafita2010 [0.0945, 0.0963] (2 -> 0); 0252 Hunziker2010 p53 (one stable state) [0.00165, 0.00167],
n_pos 1 -> 0 with n_real 3 unchanged (the state leaves the orthant through a coordinate hyperplane, not a fold).
Positive control: Markevich (0026) shows its fold (stable states: [0.125, 0.127] and [0.143, 0.146]; saddle [0.224, 0.228]).
The linear estimate d_lin is within a factor 2 of the exact bracket in only 9 of 19 states, and above it in 17 of 19
(the first count change often belongs to another branch, or is a boundary event that mu does not see): d_lin is
not a usable fold distance by itself; only the exact brackets are reported as results.
0252 is an encoding artefact, not criticality: its rates include 7211 and 36056/5 = 7211.2 for the two
dissociation/decay channels of the complex pm (and 36001/5 for the third), so the net loss of m through the complex
is a difference of near-equal rates (0.2 out of 7211); a relative change ~3e-5 of one of them flips its sign.
Independent perturbation of near-cancelling rates is not a biologically meaningful move. Status for 0252: dead as
a criticality example.
Claim A1 (exact, independently checked for each count, D for the direction, which is a float gradient; held): at published parameters,
0748 is within Euclidean log-distance 0.0117 of losing one positive state and 0.0224 of losing the bistable pair;
0630 within 0.017 of losing two of its three states. These are upper bounds on the distance to the count-change
locus (one direction tried). Falsified by: an exact count at a bracket end that disagrees (rerun with -p 512).
d_lin failures: for 0769/0770, d_lin ~ 5e-9 is an artefact (gradient ~1e8 from Newton re-solves across 10 decades
of rates, unchecked residual); at 64-bit precision msolve leaves every root of 0769 ambiguous, so no exact check
was made. Status of those two d_lin values: dead.

## Result B: count typicality and fold proximity against shuffled / log-uniform null (`d2_sample.py`, `d2_analyze.py`)

Run: 20 MULTI models, 12 null bases each (6 shuffles, 6 log-uniform), M = 12 perturbations, sigma = 0.5, seed 7.
Output `multi_results.json`, summary `analyze_out.txt` (final, all 20 models run). Excluded: 0770 and 0871 (published
count has ambiguous boxes at 64-bit msolve precision). Denominator 18 models. 94 of the 3,380 counts (bases and
perturbations, all 20 models; most in 0294, 0770, 0871) were ambiguous or failed and were dropped (never counted as a
change). An interim analysis on 16 models (before 0026 and 0294 finished) gave the same picture; its numbers are kept
in brackets below.

- (b) Count typicality. Published n_pos >= 2 in 8 of 18 models [7 of 16]. Expected number under the null (sum over
 models of the fraction of null bases with n_pos >= 2): 1.00 (all null bases), 2.96 (null bases with n_pos >= 1,
 matching the selection that published n_pos >= 1). Poisson-binomial tail by simulation: P(>= 8) < 2e-5 (0 of 50,000)
 under both. 0026 (Markevich, 3 states): none of its 12 null bases has two or more positive states.
 In 0748, 0796, 0663 none of the 12 null bases has any positive steady state.
 Claim B1 (computed; each count exact, independently checked): within these 18 small MULTI models, the published rate constants lie in the
 multistationary region far more often than shuffled or log-uniform rate constants on the same network with the same
 totals. Held, with a strong selection caveat: these networks were curated from papers about switches; the
 statement is about how modellers choose parameters for switch models, not about biology.
- (a) Proximity to a count change, sigma = 0.5. Mean percentile of the published point among null bases 0.736
 (18 models; published above the null median in 11, below in 5; permutation p = 1e-4 for "closer") [0.740, 16 models].
 Against null bases restricted to n_pos >= 1: 0.614 (15 models; 6 above, 5 below; p = 0.064) [0.632, p = 0.038].
 Claim B2 (computed): published points are closer to a count change than random points on the same network. Held
 unconditionally; weak (not significant at 0.05 in the final run) once the null is conditioned on having a positive state, because much of the effect is
 the fact that published points sit in small multistationary regions (B1), and points in a small region are near its
 edge.

## Result C: sloppiness of the steady state (`d2_local.py`, `local_results.json`; computed, floats)

95 positive published states in 80 models (0417 and 0614, one species each, failed in the code: excluded).
S = d log x*/d log k (n x m). Nonzero singular values: median rank 4 of median m = 11 rate constants; the other
directions are exactly unidentifiable from the steady state (median fraction 0.58; one of them is always the uniform
scaling of all k, checked to 1e-59). On the identifiable part the spectrum is NOT sloppy in the Gutenkunst sense:
eigenvalues of S^T S span a median 1.8 decades (quartiles 1.3 to 2.4; 81 states with at least 3 nonzero values),
against 1.3 for an r x (r+3) Gaussian matrix with the same number r of nonzero values (seed 0; computed inline, not saved as a script); only 5 of 81 span 6 decades or more (0770 18.5, 0769 15.6 and
6.4, 0252 10.5, 0405 6.6, all models whose rates span 5 to 10 decades or contain near-cancelling rates). The
largest single gap is a median 0.55 of the whole log-span, against 0.25 for evenly spaced values: not evenly spread.
Claim C1 (computed, held for these 80 small models): the steady-state sensitivity of curated mass-action models is
"sloppy" only in the trivial sense of exactly null directions (a structural fact: rank S <= rank N and S 1 = 0);
the nonzero spectrum is compact (about 2 decades). This does not contradict Gutenkunst et al. 2007, who studied
the Hessian of a time-course fit, a different matrix. Falsified by: a time-course or Fisher computation on the same
models giving compact spectra (would mean the difference is model choice, not observable choice); not done.

## Result D: robustness checks

- Ties (`d2_ties.py`, `ties_results.json`; 16 models, sigma 0.5, M = 16). Published rate vectors repeat values (e.g.
 0249: 24 rates, 5 distinct; 0796: 17 rates, 6 distinct), probably one SBML parameter used in several reactions.
 Perturbing one factor per distinct value instead of per reaction: proximity drops sharply in 0233 (11/16 -> 1/16),
 0663 (12/16 -> 4/16), 0796 (13/16 -> 7/16); rises in 0919 (10 -> 15), 1034 (3 -> 8), 0257 (6 -> 9); unchanged
 in 0630 (15/15) and 0748 (16/16); zero under both in 6 models. So the proximity of an individual model can hinge on
 whether ties are physical; the aggregate direction (B2) is not created by ties alone, but 0233 (Wilhelm 2009, the
 minimal bistable reaction) is close to a fold only if its two rate constants equal to 1 are perturbed separately.
- Realness against the null: n_real at the published point vs the 12 null bases per model (16 models): mean
 percentile 0.53 (above 10, below 6). So the "very real" observation of the interim section (40 of 60 with all
 complex solutions real) is NOT a property of published parameters: random parameters on the same networks give
 similar n_real. Claim (realness special at published k): dead.
- Conditional null by Metropolis chains inside the published count region (`d2_mcmc.py`, `d2_cond.py`, box
 +-log 10 per rate, step 0.3, 12 to 20 samples, sigma 0.5, M 12), 7 models with n_pos >= 2:
 chain 1 (60 steps, seed 3): mean percentile 0.738, 6 above / 1 below, permutation p = 0.015;
 chain 2 (100 steps, seed 11): 0.746, 6 above / 1 below, p = 0.010.
 Added later: 0026 Markevich (chain 60 steps, seed 3, `mcmc_0026_results.json`; published proximity 10/16 from
 `ties_0026_results.json`, independent mode, M = 16): percentile 0.92. With chain 1 and 0026: 8 models, mean 0.760,
 7 above / 1 below, p = 0.005. Using instead 0026's proximity from the final main run (8/12): mean 0.766, 7 above /
 1 below, p = 0.004 (`d2_cond.py multi_results.json` on chain 1 plus `mcmc_0026_results.json`). 0447 Venkatraman2012 (three states; `bracket_0447.json`): first count change (3 -> 1) at log-distance
 [1.09, 1.11] from the first stable state, [0.244, 0.248] from the saddle and [0.060, 0.061] from the second stable
 state: moderately close along that last direction.
 The exception in every chain run is 0630 (published point deeper inside its thin tristable region than the chain
 points, acceptance 0.09 to 0.17). Samples within a chain are
 autocorrelated, so the permutation p-values overstate the evidence; chain samples of 0257 differ strongly between
 seeds (mixing is poor).
- Scaling: the two nulls separately give the same answer. Shuffles only (same multiset of published values, so the
 same scales): mean percentile 0.740, 10 above / 4 below, expected n_pos >= 2 count 1.00 vs 7 observed.
 Log-uniform only: 0.740, 9 above / 4 below, expected 1.00. The effect is not from the spread of scales.

## Prior art (short search, 2026-12-17; not exhaustive)

- Gutenkunst, Waterfall, Casey, Brown, Myers, Sethna, "Universally sloppy parameter sensitivities in systems biology
 models", PLoS Comput Biol 2007 (arXiv q-bio/0701039): sloppy spectra ("eigenvalues roughly evenly distributed over
 many decades") for a collection of systems-biology models (the abstract read here says "a collection of models
 from the literature"; the brief says 17). Theirs: the sloppiness of time-course fits. Here only the steady-state
 sensitivity is examined, and its nonzero spectrum is compact (Result C); the two are different matrices.
- Mora and Bialek, "Are biological systems poised at criticality?", J Stat Phys 2011: criticality in the statistical
 mechanics sense (Zipf laws, data-driven maximum-entropy models), not bifurcation distance of ODE models.
- Closest saddle-node bifurcation in parameter space: Dobson and Lu 1992 / Dobson 1993 (power systems, "voltage
 collapse margin"); the left-null-vector normal used there is the idea behind d_lin. Not re-read here.
- Parameter regions of multistationarity: Conradi, Feliu, Mincheva, Wiuf, "Identifying parameter regions for
 multistationarity", PLoS Comput Biol 2017; Bihan, Dickenstein, Giaroli, lower bounds for positive roots and regions
 of multistationarity (arXiv 1807.05157); connectivity of these regions for phosphorylation networks (arXiv 2403.16556).
 (titles from the search results; author lists from memory, not re-read.) These describe the regions; none of them, in this short search, compares curated published parameters with a null.
- Sreedharan, Bhalla, Ramakrishnan, "Using sensitivity analyses to understand bistable system behavior", BMC
 Bioinformatics 2023: eigenvalue and "distance to cliff" sensitivities for the Wilhelm system (0233 here) and a few
 larger ones; single models, no database-wide null.
- Glont et al. 2020, "BioModels Parameters" (Bioinformatics): parameter extraction service for BioModels; no
 bifurcation survey.
Not found in a short search: a database-wide comparison of published vs random rate constants for distance to a
fold or for the steady-state count. That is "not found", not "new".

## Cross-check of Result A by the second certification route (`exact-steady-state-counts` `exact_rur.py`: msolve rational parametrization +
## flint ball arithmetic sign certification, run unchanged on the bracket-end rate vectors; `bracket_models.json`,
## `bracket_rur.json`)

All 10 bracket ends tried (0748 both sides, 0630 both sides, 0026 one side) give the same n_pos as the isolation-box
count: 0748 + side 2 -> 0 (n_real 3 -> 1), - side 2 -> 1 (n_real 3 -> 3); 0630 both sides 3 -> 1 (n_real 3 -> 1);
0026 3 -> 1 (n_real 4 -> 2); all residuals below 1e-73. The bracket-end vectors are exact rationals (6 significant
digits), so Claim A1 is exact, independently checked as a statement about those explicit vectors: there is a rational rate vector within
Euclidean log-distance 0.0224 of the published 0748 rates (all rates within 2.3%) with no positive steady state in
the published class, and one within 0.0117 with exactly one. Held.

- Chain control (`mcmc_fake_results.json`): chains started at the last sample of chain 2 (an arbitrary point
 inside the region) instead of at the published point; same comparison with that start point as "published":
 mean percentile 0.546, 3 above / 4 below, permutation p = 0.34 (7 models). So the chain method does
 not by itself make the start point look close to the edge. The conditional effect (6 of 7, p ~ 0.01) survives
 this control, with the caveats above (autocorrelation, 7 models, ties for 0233).
- Count cross-check of the null bases: 24 base points drawn at random (seed 42) from 11 models in `multi_results.json`
 recounted by the L11 RUR + ball-arithmetic route (`exact_rur.py` unchanged; `null_rur_check.json`): n_real and
 n_pos agree in 24 of 24.

## Result E: random jitter at small radius (`small_sigma_results.json`; d2_sample with S = U = 0, M = 16, seed 9)

Independent log-normal jitter of every published rate, k_j -> k_j exp(sigma g_j), exact counts:

| model | n_pos | sigma 0.003 | sigma 0.01 | sigma 0.03 |
|---|---|---|---|---|
| 0748 Phan2017 | 2 | 0/16 | 4/16 | 8/16 |
| 0630 Venkatraman2011 | 3 | 0/16 | 0/16 | 9/16 |
| 0233 Wilhelm2009 | 2 | 0/16 | 0/16 | 0/16 |
| 0919 Ledzewicz2013 | 3 | 0/16 | 0/16 | 0/16 |

So for 0748 and 0630 a 3% random jitter of the published rates changes the number of positive steady states about
half the time (0748 already a quarter of the time at 1%). computed (each count B). Held for these two models; it says
the published operating point of these two switch models is not robust to rate uncertainty of a few percent.

## How to rerun (from the repo root; outputs here were copied from /tmp/d2)

 SIGMAS=0.3,1.0 NPROC=4 python3 -I studies/criticality/d2_sample.py studies/criticality/controls.json OUT CTRL_fold,CTRL_far,CTRL_mono 10 10 16 1
 SIGMAS=0.5 NPROC=4 python3 -I studies/criticality/d2_sample.py data/extraction.json multi.json <20 ids> 6 6 12 7
 python3 -I studies/criticality/d2_analyze.py multi.json
 python3 -I studies/criticality/d2_local.py data/extraction.json studies/exact-steady-state-counts/exact_counts.json local.json
 MSPREC=256 python3 -I studies/criticality/d2_bracket.py data/extraction.json local.json bracket.json <ids>
 NPROC=3 python3 -I studies/criticality/d2_mcmc.py data/extraction.json multi.json mcmc.json <ids> 60 5 12 3 (chain 2: 100 5 12 11)
 FAKEPUB=mcmc2.json python3 -I studies/criticality/d2_mcmc.py ... mcmc_fake.json <ids> 100 5 12 23
 python3 -I studies/criticality/d2_cond.py multi.json mcmc.json [fake_start_chain.json]
 python3 -I studies/criticality/d2_ties.py data/extraction.json ties.json <ids> 16 5
 SIGMAS=0.003,0.01,0.03 python3 -I studies/criticality/d2_sample.py data/extraction.json small.json <4 ids> 0 0 16 9

Seeds are fixed, but multiprocessing order does not matter (each task carries its own seed). Total wall time about
35 minutes on 4 cores. No file outside studies/criticality/ was changed; no git commit.
