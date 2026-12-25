# earlier study `markevich-rebinding`: does the M–MKP3 rebinding complex cause oscillation in Markevich 2004 (BIOMD0000000026)?

Independently checked in `markevich-no-hopf` (results/markevich-no-hopf); check `markevich-no-hopf` corrections applied .
status as in CLAIMS.md (A Lean, B checker, C reviewed proof, D computed, E quoted). Nothing here is certified
except where it points to earlier certificates.

## Bottom line

1. **At the published constants: no Hopf point and no unstable focus, for every total (D-exact, check `markevich-no-hopf`).** At the published constants, for every total concentration, every positive steady state of BIOMD0000000026 has at
 most one eigenvalue with non-negative real part, and that eigenvalue is real: Hurwitz determinants H1–H7 of the
 class Jacobian are polynomials with only positive coefficients in the steady-state coordinates. The same holds for
 every value of the M + MKP3 rebinding on-rate with the other constants published. So there is no Hopf bifurcation
 and no unstable focus; the published model is bistable (saddles), not oscillatory. Periodic orbits not born from a
 steady-state instability are not excluded.
 The check `no-hopf-irreversible-lean-and-dead-end` lead ("the published model already contains the dead end at Kd ≈ 78 nM, inside the window") **fails
 (W)**: 78 nM is not enough by itself, and the published model is bistable, not oscillatory.
2. **At the two certified Hopf points A and B of E2 (`cert_pubtotals_026`, `cert_near_026`, constants at 15 s.f.),
 deleting the rebinding step M + MKP3 → M_MKP3 (reaction 15) leaves no unstable focus and no Hopf point for any
 totals (D-exact, check `markevich-no-hopf` `symb_points.py`: H1–H7 positive).** The study's grid counts (0 of 175,616 without it; 174 and
 396 with it) are float evidence, superseded by the exact statement. This is specific to A and B.
3. **Kd window (D; positives exact-confirmed by check `markevich-no-hopf` `window_exact.py`).** With the other 15 constants at A (or B),
 unstable foci exist for Kd(M–MKP3) 0.0026–0.047 nM at A and 0.185–1.85 nM at B, and none were found at 0.0015 or
 ≥ 0.083 nM (A) or ≤ 0.104 or ≥ 3.3 nM (B) at 0.25-decade resolution. A and B are 1–2.75 decades from the
 published constants, so "near-published" is a misnomer; the window is conditional on them. The model's 78 nM is
 outside both windows.
4. **Necessity over rate space is false (W for "reaction 15 is necessary").** E2 certified a Hopf point in MIN-B =
 0026 − {1, 4, 7, 12, 15}; adding back the reverses 1, 4, 7, 12 preserves a nondegenerate Hopf point (Banaji 2018,
 inheritance; quoted), so 0026 with reaction 15 deleted has a Hopf point for some constants. That orbit is unstable
 (l1 = +0.0105 for MIN-B); whether *stable* oscillation needs reaction 15 is open. The study's revert controls were
 float/threshold artefacts (W); check `markevich-no-hopf`'s exact controls (`controls_exact.py`, `revert_exact.py`):

 | deletion | A | B |
 |---|---|---|
 | h₋6 (reaction 15) | none (proof) | none (proof) |
 | k₋1 | foci remain | none found |
 | h₋4 | foci remain | none found |
 | k₋3, h₋1, h₋3 | foci remain | foci remain |

 So h₋6 is the only one of the six reverse steps whose deletion removes oscillation at both points, and the only
 one with a proof.
5. **Root locus in the rebinding strength (D-exact affine; D at 30 exact states).** The characteristic polynomial on
 the class is affine in w (rank-one change). At fixed free (M, MAPKK, MKP3), the right-half-plane count goes
 1 (w = 0, a saddle) → 2 complex (w = 1) → 0 (w → ∞), with det(−A) changing sign between w = 0 and 1, at all 30
 exactly confirmed foci. Moving w at fixed free coordinates changes the totals (M_MKP3 absorbs it), so this is a
 root locus, not a bifurcation path at fixed totals. earlier study `dead-end-criterion`'s criterion (det ≠ 0 for all w > 0) does not apply.
6. **Knockout at identical totals (D, simulation).** Study: at A's parameters and totals a perturbed steady state grows
 into a sustained cycle; with k15 = 0 it settles. check `markevich-no-hopf` (own code, BDF rtol 1e-9) at A, totals (852.4, 68.5, 151.3) nM:
 a cycle with Mpp peak-to-peak 4.3843 nM, period 8.1 s, unchanged over 3,000–30,000 s; with h₋6 = 0 it settles.
 The study's statement that A's oscillatory states lie ≥ 10^0.7 from the published totals is withdrawn (W): check `markevich-no-hopf`
 found an exactly confirmed focus 10^0.076 away (`nearest.py`).
## What is not shown
- No new certificate: the Hopf points are E2's certified ones (exact, independently checked there); the knockout and Kd results are float
 eigenvalue scans on a grid (a thin oscillatory region between grid points could be missed).
- Necessity of reaction 15 over **all** rate constants is not proved.
- Biology: the fitted Kd (0.002–2 nM) is not checked against any measurement; the Markevich supplement was not read
 (check `no-hopf-irreversible-lean-and-dead-end` could not fetch it). Time unit: model seconds; periods 3–5 s here are far from the ~47 min in earlier study `dead-end-criterion`'s
 scan, which used a different (assumed) off-rate.
- Point A's oscillatory states lie at totals 10^0.7 or more from the published (500, 50, 100) nM; at exactly the
 published totals, oscillation needs E2's fitted constants (certificate `cert_pubtotals_026`).

## Literature (searched 2026-12-18; "not found in sources read")
Read or abstracts checked: Markevich, Hoek & Kholodenko 2004 (PMC2172246; bistability, not oscillation);
Chickarmane, Kholodenko & Sauro 2007 ([doi](https://doi.org/10.1016/j.jtbi.2006.05.013); oscillation from added
transcriptional/cascade feedback, not from the cycle itself); Rubinstein et al. 2016 (PMC4945148; ERK network
oscillates via processive/distributive mixing); Obatake, Shiu, Tang & Torres 2019 (arXiv 1903.02617; reduced ERK
network: no reaction binds S00 to F or earlier to E, i.e. no rebinding of a final product to the enzyme that made it);
Suwanmajo & Krishnan 2015 and Conradi, Mincheva & Shiu 2019 (mixed mechanism); Feliu et al. 2024 (cyclic distributive,
s00285-024-02114-8). **An attribution of oscillation in the Markevich elementary model to the M–MKP3 rebinding
(product rebinding by the phosphatase) was not found in sources read.** Searches were few (4); a specialist would
know the Kholodenko-group follow-ups better.

## CLAIMS.md rows (proposed)
| claim | status | evidence | kills it |
|---|---|---|---|
| 0026 at published constants: no oscillatory steady state for any totals | D | `scan.py` (48³ grid) | a focus between grid points |
| Deleting M+MKP3→M_MKP3 removes all oscillatory states at both certified near-published Hopf points | D | `knock.json` | same |
| Oscillation window Kd(M–MKP3) ≈ 0.002–0.05 nM (A), 0.13–1.9 nM (B); 78 nM outside | D | `kdscan.json` | finer grid |
| Rebinding alone (other constants published) gives no oscillation, Kd 8e3 to 8e-4 nM | D | `pubkd.json` | same |
| Rebinding converts saddle → unstable focus (RHP 1→2→0 in w); char. poly affine in w | D (affine: exact by rank-one structure, checked numerically) | `criterion.json` | — |
| check `no-hopf-irreversible-lean-and-dead-end` lead "published Kd 78 nM is in the Hopf window" | W | items 1, 3 | — |

## Files
`mklib.py` (model from `data/extraction.json`, monomial steady-state parametrization, class Jacobian), `scan.py`,
`near.py` (rate constants at E2's certificates), `knock.py`, `kdscan.py`, `pubkd.py`, `criterion.py`, `sim.py`,
`figure.py` → `fig_kd_knockout.png`, `run_quick.sh` (25 s; the three long scans take ~2.5 min, ~4 min, ~40 s).

Figure caption: (a) Number of oscillatory steady states (two complex eigenvalues in the right half-plane) found on a
56³ (40³ for the published-constants line) grid of free (M, MAPKK, MKP3), i.e. over all totals, as the M + MKP3
rebinding rate is scaled; off-rate fixed. Points A and B: E2's certified near-published constants. Dotted: the
model's Kd. (b) Doubly phosphorylated ERK, last 40 s of a 950 s run from the same perturbed state (same totals) with
the fitted rebinding rate and with it deleted.
