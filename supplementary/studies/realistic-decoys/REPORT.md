# Can one slow inert decoy create a Hopf bifurcation in a real ERK2/MEK1/MKP3 switch?

Scope: the ordered branch of the dual-phosphorylation model of Markevich, Hoek and Kholodenko (2004),
BIOMD0000000026 (`Markevich2004_MAPK_orderedElementary`). Markevich's own Fig. 2 treats the random mechanism as
the realistic one for MEK, so this is the simplified branch of that paper, not the whole of it. Question: with
this parameter set, can a single inert decoy `X + Z <-> XZ` push a bistable state to a purely imaginary
eigenvalue pair, and is the required binding physically attainable?

Answer in one line: **yes — a decoy on the MEK1·ERK2-P complex gives a certified supercritical Hopf with a
~20 min period, and a decoy on free MEK1 gives a subcritical one — but every firing design needs an
association rate 1-3 decades below a typical protein pair *and* several micromolar of ERK2, MEK1 or MKP3 held
in the decoy complex, so no design found keeps all three protein totals inside a measured cellular range.**

## Model and conventions

Species names follow the SBML: `M`, `Mp`, `Mpp` (ERK2 with 0, 1, 2 phosphates), `MAPKK` (free MEK1), `MKP3`
(free phosphatase), and the complexes `M_MAPKK`, `Mp_MAPKK`, `Mpp_MKP3`, `Mp_MKP3_dep`, `Mp_MKP3`, `M_MKP3`.
Units are nM and s. The core network, its constants and the steady-state chart come from the independent SBML
parse in `results/markevich-no-hopf/rmodel.py`; the decoy machinery is in `rdlib.py`. For a decoy,
alpha = kon*z and beta = kon*x_X + koff with z the free decoy, which gives three constraints at once:

> **kon <= beta / x_X** (from koff >= 0), **koff <= beta**, and **XZ = (alpha/koff)*x_X >= (alpha/beta)*x_X = kappa*x_X**, kappa := alpha/beta.

All three are set by beta, a quantity of the order of the oscillation frequency: the binder's kinetics must
live on the timescale of the oscillation, and the decoy complex must hold at least kappa/(1+kappa) of the
target. At the designs below kappa runs from 3.0 (`M_MKP3`) to 477 (`Mp_MKP3`), which is where the 87-99.99%
bound fractions come from.

## Constants used, and their basis in the literature

Based on articles retrieved from PubMed. The model's elementary constants are **not** measurements: Markevich
fitted the MEK branch to the time courses of Burack and Sturgill and of Ferrell and Bhatt, and four off-rates
are round placeholders (k_1 = k_3 = h_1 = h_4 = h3 = 1.000 s^-1 exactly, h_3 = h4 = 0.010). What the papers
below fix is the mechanism, the lumped constants and the concentration scale.

| Quantity | In the model (nM, s) | Basis in the literature, where the model gives one |
|---|---|---|
| MEK1-ERK2 mechanism | distributive (`k1,k_1,k2`; `k3,k_3,k4`), Km1 = 50.5, Km2 = 500 nM | nonprocessive dual phosphorylation of ERK2 by MEK1, Burack and Sturgill 1997 [DOI](https://doi.org/10.1021/bi970535d); two-collision mechanism, Ferrell and Bhatt 1997 [DOI](https://doi.org/10.1074/jbc.272.30.19008) |
| MKP3-ERK2 mechanism and specificity | ordered, distributive, pY first; h1*h2/(h_1+h2) = 3.79e6 M^-1 s^-1 | Zhao and Zhang 2001 [DOI](https://doi.org/10.1074/jbc.M103369200), kcat/Km = 3.8e6 M^-1 s^-1 for ERK2/pTpY |
| ERK2 dephosphorylation specificity across phosphatases | — | Zhou, Wang, Zhao, Brautigan and Zhang 2002 [DOI](https://doi.org/10.1074/jbc.M203969200) |
| Bistability of this parameter set | two stable states and a saddle | Markevich, Hoek and Kholodenko 2004 [DOI](https://doi.org/10.1083/jcb.200308060) |
| kon can be tuned by interface electrostatics at fixed koff | design knob used below | Selzer, Albeck and Schreiber 2000 [DOI](https://doi.org/10.1038/76744) (250-fold kon increase, koff unchanged); Schreiber, Shaul and Gottschalk 2006 [DOI](https://doi.org/10.1385/1-59745-116-9:235) |

The "1e5-1e6 M^-1 s^-1 typical protein association" range used as a yardstick below is textbook background, not
a figure from these papers. Cellular ERK and MEK abundances were measured later by Fujioka et al. 2006
[DOI](https://doi.org/10.1074/jbc.M509344200), which post-dates the model, does not cover MKP3, and is not the
source of its 500/50/100 nM defaults; it is cited here only as an independent indication of the scale.

## What was computed

1. **Bistability.** At Markevich's published constants there are exactly three steady states in the
   stoichiometric class ERK 500 / MEK 50 / MKP3 100 nM — two stable (ERK-PP 37.1 and 367.6 nM) and one saddle
   (235 nM) — and the same three-state structure holds at the design-point totals. 1178 of 64,000 grid points
   are saddles with all three core totals in 10-5000 nM, each certified by an exact rational Routh count
   (`scan_saddles.py` for the grid; the exact counts use `exact_core.routh_rhp_count` of `checks/realistic-decoys/`). This
   re-finds the bistability of the 2004 paper.
2. **Which decoys fire**, by an exact quadrant decision (real-root isolation of the rational polynomials
   Re(P*conj D) and Im(P*conj D)) over all 1178 grid saddles:

   | decoy target | exact result |
   |---|---|
   | `Mp_MAPKK`, `Mp_MKP3`, `M_MKP3`, `MAPKK` | fire at every saddle tested exactly (41 states, `MAPKK` included) |
   | `M`, `M_MAPKK`, `Mpp_MKP3` | fire at **none** of the 1178 saddles |
   | `Mp` | fires at 3 of 1178, periods 16-24 h, ceiling beta/x_X ~ 0.9-1.4e4 M^-1 s^-1 |
   | `Mp_MKP3_dep` | fires at 1 of 1178, period 178 h, ceiling 76 M^-1 s^-1 — with koff >= 1e-5 s^-1 no positive kon exists |

   The last two are physically dead, but they are not "never": the earlier float scan missed them. The
   dichotomy that matters survives and is now exact rather than sampled: the kinase-with-monophosphorylated-
   substrate complex `Mp_MAPKK` (the analogue of MpE) fires everywhere tested, while the
   kinase-with-unphosphorylated-substrate complex `M_MAPKK` (the analogue of ME) fires nowhere. This is
   verified at 1178 saddles, not proved.
3. **The binding constraint.** The largest kon found by direct optimisation over (ERK, MEK, MKP3, omega) — a
   lower bound on the true supremum, not a ceiling — with koff >= 1e-5 s^-1, decoy total <= 10 uM and
   period <= 6 h:

   | decoy target | largest kon found (M^-1 s^-1) |
   |---|---|
   | `Mp_MAPKK` (MEK1·ERK2-P) | 2.2e6 |
   | `Mp_MKP3` (MKP3·ERK2-P) | 6.6e5 |
   | `MAPKK` (free MEK1) | 7.4e4 (8.2e4 if the period cap is relaxed to 72 h) |
   | `M_MKP3` | 6.9e4 |
   | `Mpp` (ERK-PP) | 9e3 |

   Kd across the designs spans 0.0069-12 nM. Every one of these optima sits at the 10 uM cap on effective ERK,
   i.e. the ceiling is bought with unphysiological protein.
4. **Totals must include the decoy-bound protein.** `XZ` is ERK2, MEK1 or MKP3 protein, and a decoy on an
   enzyme-substrate complex sequesters two proteins per molecule:

   | design | core totals ERK/MEK/MKP3 (nM) | XZ (nM) | totals counted honestly (nM) |
   |---|---|---|---|
   | `Mp_MAPKK`, 19 min, kon 1.6e5 (headline Hopf) | 2187 / 675 / 1338 | 4741 | **6928 / 5416 / 1338** |
   | `MAPKK` (free MEK1), 32 min, kon 1.6e4 | 4490 / 478 / 1911 | 6592 | **4490 / 7070 / 1911** |
   | `Mp_MAPKK`, largest kon 1.6e6 | 564 / 60 / 108 | 3537 | **4100 / 3596 / 108** |
   | `Mpp`, largest kon 1.0e4 | 3357 / 1631 / 2643 | 8887 | **12245 / 1631 / 2643** |

   The headline design therefore needs ~6.9 uM ERK2 and ~5.4 uM MEK1, roughly an order of magnitude above
   measured cellular MEK. None of the six designs found inside a cell-like window (ERK 300-1000, MEK 300-1400,
   MKP3 50-600 nM; `cell_range.py`) stays inside it once XZ is counted: each needs a further 1.1-1.9 uM of
   sequestered ERK, MEK or MKP3. **No design found keeps all three totals inside a measured cellular range.**
   The obstruction is twofold: association 1-3 decades slower than a typical protein pair, and micromolar
   sequestration of the proteins whose cycle is being studied.
5. **Two Hopf points, with an exact existence certificate.**
   - **Decoy on `Mp_MAPKK`** (kon = 1.6e5 M^-1 s^-1, koff = 9.06e-4 s^-1, Kd 5.7 nM): along the rational family
     that scales the free decoy at fixed core state, the reduced extended characteristic polynomial has, in
     exact rational arithmetic, 2 right-half-plane roots with H8 < 0 at s = 1 and 0 with H8 > 0 at s = 1.01,
     while a_n > 0 and H1..H7 > 0 at both ends. So a **simple purely imaginary pair exists at some
     s\* in (1, 1.01)** — decoy total between 9653.8 and 9750.3 nM — with the rest of the spectrum strictly
     stable. The pair sits at omega = 5.450065e-3 (period 19.2 min) with the next eigenvalue at -0.21, and
     Re lambda crosses transversally (dRe lambda/ds = -1.73e-3 per unit relative decoy). The first Lyapunov
     coefficient is **l1 = -3.24e-7** (50-digit arithmetic): **supercritical**. Simulation gives a limit cycle
     of period 19.7-19.8 min.
   - **Decoy on free `MAPKK`** (kon = 1.6e4 M^-1 s^-1, koff = 1.9e-4 s^-1, Kd 12 nM): the same exact bracket
     gives s\* in (0.95, 1), decoy total 7106-7480 nM, omega = 3.239368e-3, next eigenvalue -0.12,
     dRe lambda/ds = -2.37e-3, and **l1 = +2.11e-6**: **subcritical**. Continuing the established cycle across
     the bifurcation, it persists to 5% past onset on the linearly stable side with an ERK-PP amplitude of
     ~2005 nM and a period of 68 min — hysteresis.

   Earlier runs quoted square-root growth of the amplitude as evidence of supercriticality. That does not hold
   up: amplitude at a fixed distance past onset depends on the size of the initial perturbation (0.33 nM from a
   1e-5 kick against 143 nM from a 2% kick at the same parameters), so the asymptotic regime was never reached.
   Criticality rests on the sign of l1.
6. **Fast decoys cannot do it**, consistent with the general fast-binder result: the firing designs obey
   koff <= beta, with beta of the order of the oscillation frequency. (The earlier claim that koff sits "at or
   near the imposed floor" is wrong for the short-period designs, whose koff is 1.9e-4 to 9.1e-4 s^-1, two
   orders above the floor; it is the bound koff <= beta that does the work. In the `best_kon` and cell-range
   designs koff is pinned at the 1e-5 s^-1 floor, a 28-hour residence time, so those are stoichiometric sinks
   rather than slow binders.)

## What an experimentalist could do

In-vitro reconstitution at the headline design is the wrong first experiment: it needs 5-7 uM of purified MEK1
and ERK2, a phospho-state-selective catalysis-silencing clamp with a 1e-4 s^-1 off-rate, a regenerated ATP pool
over hours to days (the model has no ATP variable, so the long-period designs tacitly assume constant ATP),
stable MKP3 over that time, and a readout that is not itself an ERK decoy. In order of feasibility:

1. **Test the binder theory on the switch, not on the oscillation.** The same (alpha, beta) framework predicts
   how a slow binder moves the two saddle-node thresholds of the bistable ERK switch and the width of its
   hysteresis loop. That is a dose-response with a Phos-tag or phospho-MS endpoint, in the regime (nM Kd, uM
   binder) where reagents exist. Oscillation at 20 min is the rarest corner of the parameter space;
   threshold-and-hysteresis shifts are the generic consequence.
2. **Build the binder from a tunable scaffold and measure it.** A DARPin, monobody or D-motif peptide against
   free MEK1 or free MKP3, with charge-reversal mutations outside the interface, moves kon over about two
   decades at nearly constant koff — the knob the theory needs, and the design route of Selzer, Albeck and
   Schreiber. SPR gives (kon, koff) per variant, so each reagent is placed on the (kon, Kd) map before any
   dynamics experiment.
3. **Use the natural slow decoys.** Scaffolds and anchors — KSR1, PEA-15, MP1/p14, nuclear and cytoplasmic
   anchoring of ERK — hold MEK or ERK in slowly exchanging pools, which is the "slow, abundant, inert" decoy the
   theory wants with no chemistry required. Titrating a scaffold against ERK-KTR single-cell dynamics is the
   cheapest test of "slow sequestration destabilises the steady state".
4. **Make the fast-binder control the primary readout.** The sharpest and cheapest prediction is the negative
   one: a conventional fast tight binder of ERK-PP (a nanomolar antibody or affibody, kon ~ 1e6) cannot produce
   the effect at any concentration, while slow-exchange sequestration of the same affinity can. Two reagents of
   matched Kd and different kon, one readout, one prediction — publishable even if no oscillation is ever seen.
5. **Change the readout.** Quenched-flow sampling with Phos-tag or phospho-MS, or calibrate a FRET sensor's own
   decoy effect by titrating sensor concentration. A high-affinity ERK sensor at micromolar protein
   concentrations is itself a decoy and can change the dynamics it is measuring.

The species-selectivity prediction stands behind all of these: a decoy on the MEK1·ERK2-P complex works and one
on the MEK1·ERK2 complex does not, at any concentration or affinity (exact at 1178 saddles, not proved). But the
required reagent must grip the enzyme-substrate interface, discriminate the substrate's phospho-state, and
silence catalysis; the obvious candidates do not. Catalytically dead MKP3 (C293S) and kinase-dead MEK sequester
ERK species, which by the table above need kon <= 1e4 M^-1 s^-1, so they are predicted not to work. In the model
`Mp_MAPKK` decays at k_3 + k4 = 16 s^-1, a mean lifetime of 62 ms, while the headline design asks a decoy to hold
it with koff = 9.06e-4 s^-1, an 18-minute residence time: a ~17,000-fold stabilisation of a transient Michaelis
complex, freezing one MEK1 and one ERK2 per decoy molecule. Compound-stabilised kinase complexes exist
(allosteric MEK inhibitors stabilise RAF-MEK; molecular-glue degraders stabilise neo-complexes), so the class is
not absurd, but this reagent is far beyond anything demonstrated.

## Status of each statement

- Three steady states and the saddle count: exact rational Routh counts at the quoted states and at all 1178
  grid saddles.
- Firing and non-firing species: exact quadrant decision by real-root isolation, over all 1178 grid saddles.
  The "fires at none" entries are exact over that set, not a proof for all parameters.
- Largest kon values: direct optimisation in double precision; each is a lower bound on the supremum.
- Existence of the two purely imaginary pairs: exact rational Hurwitz sign change bracketing s\*.
- Transversality and criticality: double and 50-digit arithmetic, not certified.
- Periods, amplitudes and hysteresis: simulation.
- The experiments are predictions of this model, to be tested.

## Limits

One published parameter set, and the ordered branch of it; the scans cover states and decoy parameters, not
rate-constant uncertainty. Enzyme-substrate complexes are transient, so the free-protein decoys carry the honest
biological conclusion, and those face the harsher association ceiling. Nothing here was checked against an
in vitro measurement of a decoy effect; no such experiment is known to the author from the sources read.

## Files

`rdlib.py` (model, decoy, criterion), `scan_saddles.py`, `fire_scan.py`, `diagnose.py` (writes the 21 MB
`diagnose.json` of per-(saddle, frequency) binding constraints, not stored here), `frontier.py`,
`cell_range.py`, `hopf_check.py`, `lyap.py`, `sim_scaling.py`, with their JSON outputs; `ci.sh` runs the three
scans in about 40 s. The exact Routh counts, exact firing decision, exact Hopf brackets and 50-digit Lyapunov
coefficients quoted above come from the independent re-implementation in `checks/realistic-decoys/`.
