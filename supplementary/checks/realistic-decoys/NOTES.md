# Independent check: decoys in BIOMD0000000026 (Markevich 2004 ERK2/MEK1/MKP3)

Independent re-implementation and adversarial testing.
Target: `../../studies/realistic-decoys/REPORT.md`.
Code and output in this folder (`mymodel.py`, `exact_core.py`, `fast.py`,
`sel_exact.py`, `never_all.py`, `hopf_exact.py`, `lyap_mine.py`, `sim_mine.py`, `hyst2.py`, `bistable.py`,
`recount.py`, `eff_tot.py`, `push_kon.py`, `push_percap.py`, `witness.py`, plus `*.json`/`*.log`).

## 0. What I rebuilt, and whether it agrees

The model was rebuilt twice from scratch and cross-checked against each other: once from
`data/extraction.json` (exact rational stoichiometry and rate constants) and once from my own parse of the
SBML XML. Species order, all 16 mass-action reactions, all 16 rate constants and all initial values agree
exactly (`mymodel.py`, asserted at import). The three conserved pools were *found* from the integer left
null space, not assumed, and `rank N = 11 - 3` was checked. The steady-state chart was re-derived
independently from the complex and flux balances; every state it returns is verified `f(x) = 0` exactly in
rational arithmetic.

With that independent build I reproduce the study's numbers exactly, not approximately:

* the 40³ grid gives **1178** states with ≥1 unstable eigenvalue and all three totals in [10, 5000] nM, all
  of them with exactly one unstable direction, with the same total ranges (`recount.py`);
* at every design point in `frontier.json`, my α, β and koff agree with theirs to all printed digits
  (`eff_tot.py`);
* at both claimed Hopf points the extended Jacobian has a purely imaginary pair at exactly the claimed ω
  (residual ≤ 2.3e-13, Re λ ≤ 8e-17), with the next eigenvalue at −0.21 / −0.12 (`spec_check.py`).

So the arithmetic is sound. The problems are in what the numbers are claimed to *mean*.

---

## 1. Verdicts

### Claim 1 — bistability with saddles at published constants and realistic totals — **UPHELD, and strengthened**

The study only counted states with one unstable eigenvalue, which by itself is a saddle, not bistability.
I closed that gap: solving for *all* steady states at fixed totals (`bistable.py`) gives **exactly three**
states — two linearly stable, one saddle — at Markevich's own defaults (ERK 500 / MEK 50 / MKP3 100 nM:
Mpp = 37.1, 235 (saddle), 367.6 nM) and at both design-point total triples. Exact certification: the number
of right-half-plane eigenvalues is now computed by an **exact Routh array in rational arithmetic**
(`exact_core.routh_rhp_count`), confirming "exactly one unstable eigenvalue" at 41 sampled states and at all
1178 grid saddles — no floating-point eigenvalue counting involved.

Replacement text for §1 of the report:

> At Markevich's published constants there are exactly three steady states in the stoichiometric class
> ERK 500 / MEK 50 / MKP3 100 nM — two stable (ERK-PP 37 and 368 nM) and one saddle (235 nM) — and the same
> three-state structure holds throughout the grid: 1178 of 64 000 grid points are saddles with all totals in
> 10–5000 nM, each certified by an exact rational Routh count. This re-finds the bistability of the 2004 paper.

### Claim 2 — species-selective firing, with four species that "never" fire — **PARTLY FALSIFIED**

I replaced the float scan over a 300-point ω grid by an **exact decision procedure**: the quadrant condition
Re Φ(iω) < 0, Im Φ(iω) > 0 is equivalent (|D|² > 0) to A(ω) = Re(P·conj D) < 0 and B(ω) = Im(P·conj D) > 0 with
D(iω) = iω·R_X(iω); A and B are polynomials with rational coefficients, so "does any ω > 0 fire?" is decided
by isolating their real roots exactly and evaluating signs on every interval of (0, ∞)
(`exact_core.firing_decision`). This decides the question at a state, rather than sampling frequencies.

Run over **all 1178 grid saddles** (`never_all.py`):

| species | report | exact result (1178 saddles) |
|---|---|---|
| `M`, `M_MAPKK`, `Mpp_MKP3` | never (sampled) | **never** — exact, at every one of the 1178 saddles |
| `Mp_MKP3_dep` | "never fires" | **fires at 1 saddle** (free (M,MEK,MKP3) = (49.24, 88.86, 8.377)), ω = 9.78e-6, period 178 h, β/x_X = 76 M⁻¹s⁻¹ |
| `Mp` | 1/300 | fires at 3 of 1178 (periods 16–24 h, β/x_X ≈ 0.9–1.4e4 M⁻¹s⁻¹) |
| `Mp_MAPKK`, `Mp_MKP3`, `M_MKP3`, `MAPKK` | always / 293 of 300 | fire at every one of the 41 states I tested exactly, `MAPKK` included |

So the dichotomy "`Mp_MAPKK` always, `M_MAPKK` never" survives (and is now exact, not sampled), but the claim
that `Mp_MKP3_dep` never fires is **false**, and the report's own hedge ("the 'never fires' entries are
sampling, not exclusion") was the right instinct and should have governed the headline sentence. Note the
firing it missed is harmless physically (β/x_X = 76 M⁻¹s⁻¹ and a 178-hour period, and with koff ≥ 1e-5 s⁻¹ no
positive kon exists at all), which is the honest way to state it.

Replacement text:

> Decoys on `Mp_MAPKK`, `Mp_MKP3`, `M_MKP3` and free `MAPKK` fire at every saddle tested by the exact
> quadrant decision; decoys on `M`, `M_MAPKK` and `Mpp_MKP3` fire at none of the 1178 grid saddles (exact,
> not sampled). `Mp` and `Mp_MKP3_dep` fire at isolated saddles (3 and 1 of 1178) but only at frequencies
> corresponding to 16–178 h periods and with ceilings β/x_X of 1e4 down to 1e2 M⁻¹s⁻¹, i.e. with no
> physically realisable binder. The kinase-with-unphosphorylated-substrate complex `M_MAPKK` never fires,
> matching the dual-futile-cycle theory; this is verified, not proved.

### Claim 3 — the binding constraint is slowness, with stated ceilings, Kd 0.01–10 nM, totals 1–10 µM, bound 87–99.9% — **DIRECTION RIGHT, PRESENTATION WRONG IN THREE WAYS**

(a) **The derivation is correct.** α = kon·z, β = kon·x_X + koff with z free decoy; koff ≥ 0 gives
kon ≤ β/x_X, and I confirm each tabulated "max kon" equals β/x_X at that state to 3 digits. But the same
quadrant data give two more constraints that the report does not state and which are the real content:

> koff ≤ β and XZ = (α/koff)·x_X ≥ (α/β)·x_X = κ·x_X, κ := α/β.

Both the on- and the off-rate are bounded by β, a quantity of the order of the oscillation frequency; and the
decoy complex must hold at least κ times as much target as is left free, so the bound fraction is at least
κ/(1+κ). At the tabulated designs κ runs from 3.0 (`M_MKP3`) to 477 (`Mp_MKP3`). That single inequality
explains the 87–99.9% bound fractions and generates the next point.

(b) **The reported totals exclude the decoy-bound protein, which is most of the protein.** `XZ` is MEK, ERK or
MKP3 protein; a cell or a tube containing it contains that protein. Adding it back (`eff_tot.py`):

| design | reported core totals (nM) | XZ (nM) | honest totals ERK / MEK / MKP3 (nM) |
|---|---|---|---|
| `Mp_MAPKK`, 19 min, kon 1.6e5 (the headline Hopf) | ERK 2187 / MEK 675 / MKP3 1338 | 4741 | **6928 / 5416 / 1338** |
| `MAPKK` (free MEK1), 32 min, kon 1.6e4 | ERK 4490 / MEK 478 / MKP3 1911 | 6592 | **4490 / 7070 / 1911** |
| `Mp_MAPKK` best kon 1.6e6 | 564 / 60 / 108 | 3537 | **4100 / 3596 / 108** |
| `Mpp` best kon 1.0e4 | 3357 / 1631 / 2643 | 8887 | **12245 / 1631 / 2643** |

Worse, the "cell-like window" result does not survive its own window: **none** of the six cell-range designs
(ERK 300–1000, MEK 300–1400, MKP3 50–600 nM) stays inside it once XZ is counted — each needs 1.1–1.9 µM of
extra sequestered ERK, MEK or MKP3 (`eff_tot.py` tail / this review's cell-range table). A decoy on an
enzyme–substrate complex sequesters **two** proteins per molecule, so the `Mp_MAPKK` designs put ~5 µM of MEK1
into a frozen complex, roughly an order of magnitude above measured cellular MEK.

(c) **The "ceilings" are sample maxima, not ceilings.** They are maxima over 300 sampled saddles and a 240-point
ω grid, with kon taken from a 26-point grid; the error can only go one way (the true supremum is at least that
large), so the sentence "a decoy on a free protein must associate 1–3 decades more slowly" is not established
by them. Direct optimisation over (M, MEK, MKP3, ω) with the same caps (`push_kon.py`) raises them:
`MAPKK` 6.3e4 → **7.4e4**, `M_MKP3` 4.0e4 → **6.9e4**, `Mp_MKP3` 4.0e5 → **6.6e5**, `Mp_MAPKK` 1.6e6 → **2.2e6**
M⁻¹s⁻¹. Relaxing the 6-hour period cap to 72 h changes the free-MEK ceiling only from 7.4e4 to 8.2e4
(`push_percap.py`), so the conclusion *is* robust in direction — but every one of those optima sits at my 10 µM
cap on effective ERK, i.e. the ceiling is bought with unphysiological protein. Also, the quoted Kd range is
0.01–10 nM where the designs span 0.0069–12 nM.

Replacement text for §3:

> For a decoy on X firing at frequency ω, the quadrant criterion fixes (α, β) and hence three constraints at
> once: kon ≤ β/x_X (from koff ≥ 0), koff ≤ β, and XZ ≥ (α/β)·x_X. All three are set by β, which is of the
> order of the oscillation frequency, so the binder's kinetics must live on the timescale of the oscillation.
> The largest kon found by direct optimisation (not a grid maximum; still only a lower bound on the true
> supremum) is 7e4–8e4 M⁻¹s⁻¹ for free MEK1, 9e3 for ERK-PP, 7e4 for MKP3·ERK, 7e5 for MKP3·ERK-P and
> 2e6 for MEK1·ERK-P. Every firing design needs the decoy complex to hold 87–99.99% of its target, which
> means 1–9 µM of ERK, MEK1 or MKP3 held in the decoy complex, over and above the free-cycle totals; counted
> honestly, no design we found keeps all three protein totals inside a measured cellular range. The obstruction
> is therefore twofold: association must be 1–3 decades slower than a typical protein pair, and the decoy must
> sequester several micromolar of the very proteins whose cycle is being studied.

### Claim 4 — two genuine Hopf points, supercritical (20 min) and subcritical — **UPHELD, and upgraded to an exact certificate; one sub-claim (√-law amplitudes) not reproducible**

Independent verification:

* spectrum: purely imaginary pair at ω = 5.450065e-3 (`Mp_MAPKK`) and 3.239368e-3 (`MAPKK`), all other
  non-structural eigenvalues ≤ −0.12 (`spec_check.py`);
* transversality: Re λ is linear through zero in the decoy level with dRe λ/ds = −1.73e-3 and −2.37e-3 per unit
  relative decoy (`crit_scan.py`), the design points sitting at Re λ ≈ 1e-16;
* criticality: my own mpmath (50-digit) first Lyapunov coefficient, with my own B(·,·) built from my reaction
  list and a projection onto the stoichiometric subspace, gives **l1 = −3.24e-7** (`Mp_MAPKK`, supercritical)
  and **l1 = +2.11e-6** (`MAPKK`, subcritical) — both signs agree with the study (`lyap_mine.py`). Note their
  own `lyap.py` used `orth(N)` for the basis, which is correct; my first attempt with a QR basis silently gave
  a wrong reduced matrix, so this is a real, not a cosmetic, check;
* **exact certificate (new).** Along the exactly-rational family "scale the free decoy at fixed core state", the
  reduced extended characteristic polynomial and all its Hurwitz minors are exact rationals. For `Mp_MAPKK`:
  at s = 1 the exact Routh count is 2 RHP roots with H₈ < 0, at s = 1.01 it is 0 with H₈ > 0, while a_n > 0 and
  H₁…H₇ > 0 at both ends — so a **simple pair of purely imaginary eigenvalues exists at some s\* ∈ (1, 1.01)**
  (decoy total between 9653.8 and 9750.3 nM) with the remaining spectrum strictly stable. For `MAPKK` the
  bracket is s\* ∈ (0.95, 1) (decoy total 7106–7480 nM) (`hopf_exact.py`). This removes the report's
  "no exact rational witness" caveat for existence (criticality is still double/50-digit precision only);
* simulation: at the `Mp_MAPKK` point the limit cycle has period **19.7–19.8 min** (claim: 19.7–21.9) and at the
  `MAPKK` point the large cycle has amplitude **2005 nM ERK-PP, period 68 min** (claim: ~2000 nM, 72–104 min);
  hysteresis is confirmed properly by continuing the established cycle across the bifurcation: it persists to
  5% past onset on the linearly stable side with amplitude ~2000 nM (`hyst2.py`), which the report's cruder
  test only indicated.

The one sub-claim that does **not** reproduce is the square-root amplitude law offered as confirmation of
supercriticality. In my family the amplitudes at the same relative distances (0.25%, 0.5%, 1%) are 143, 147,
155 nM — ratios 1.03 and 1.05, not the reported 1.386 and 1.357. The reason is that neither set of runs is in
the asymptotic regime: starting from a small (1e-5) perturbation at 0.25% past onset the trajectory settles on
a cycle of amplitude **0.33 nM**, while a 2% perturbation at the same parameters goes to a **143 nM** cycle
(`amp_small.py`). The measured "amplitude" therefore depends on the size of the initial kick and on which
continuation family is used, and the quoted ratios are not evidence of criticality. The l1 sign is the evidence;
the √-law sentence should be deleted or replaced by "amplitude growth consistent with a supercritical onset
was not resolved numerically; the criticality rests on l1 < 0".

### Claim 5 — experimental predictions A/B — **A is not testable as written; B is weaker than stated; the proposed readout is itself a decoy**

* Prediction A asks an experimentalist to compare a reagent binding MEK1·ERK2-P with one binding
  MEK1·ERK2. These two targets differ by one phosphate on the substrate's activation loop, buried in the
  enzyme–substrate interface; the reagent must grip the interface while discriminating the substrate's
  phospho-state, *and* be catalytically silent (the model's XZ cannot react at all). No reagent class is named
  that could do this, and the report's own "candidate reagents" paragraph concedes that the obvious ones
  (kinase-dead MEK, C293S MKP3) target the wrong species.
* Prediction A also says "never, at any concentration or affinity". My exact scan supports that for `M_MAPKK` at
  1178 saddles, which is strong evidence but not a proof, and the report should say so (it does, in §"Status",
  but not in the prediction).
* Prediction B (abrupt-with-hysteresis for free MEK vs smooth-with-√-growth for the complex) rests half on the
  √-law that I could not reproduce. The hysteresis half is solid and is the part worth proposing.
* The proposed readout — "FRET sensor" for ERK-PP at µM protein concentrations — is itself a high-affinity ERK
  binder present at comparable concentration, i.e. a decoy. By this theory's own logic it can change the
  dynamics it is measuring. This belongs in the prediction, not in a footnote.
* Physical honesty of the `Mp_MAPKK` decoy. In the model `Mp_MAPKK` decays with rate k₋₃ + k₄ = 16 s⁻¹, a mean
  lifetime of **62 ms**; the headline design asks a decoy to hold that complex with koff = 9.06e-4 s⁻¹, a
  residence time of **18 minutes** — a ~17 000-fold stabilisation of a transient Michaelis complex, which also
  freezes one MEK1 and one ERK2 per decoy molecule. Compound-stabilised kinase complexes do exist (allosteric
  MEK inhibitors stabilise the RAF–MEK complex, and "molecular glue" degraders stabilise neo-complexes), so the
  class is not absurd, but a 17 000-fold-stabilised, catalytically silent, phospho-state-selective MEK·ERK-P
  clamp is far beyond anything demonstrated, and the report's single sentence in "Limits" understates it. In the
  `best_kon` and all cell-range designs koff is pinned at the imposed floor of 1e-5 s⁻¹ — a 28-hour residence
  time — so those designs are not "slow binders" but stoichiometric sinks.
* Claim 5's sentence "every firing design here has koff at or near the imposed lower bound" is **wrong as
  written**: the shortest-period designs have koff = 1.9e-4 to 9.1e-4 s⁻¹, two orders above the floor. The
  correct statement is the bound koff ≤ β derived above.

### Claim 6 — literature constants and sources — **TWO CITATIONS ARE WRONG; ONE PROVENANCE CLAIM IS OVERSTATED**

Checked against PubMed; all article metadata below is from PubMed and DOIs are given as links:

* **Correct.** Burack & Sturgill 1997, "The activating dual phosphorylation of MAPK by MEK is nonprocessive"
  ([DOI](https://doi.org/10.1021/bi970535d), PMID 9166761) — the paper does conclude that the mechanism of ERK2 activation by MEK1 in vitro is nonprocessive. Ferrell & Bhatt 1997
  ([DOI](https://doi.org/10.1074/jbc.272.30.19008), PMID 9228083) — it finds a two-collision, distributive mechanism rather than a single-collision processive one, and also, relevant to the model's *ordered* idealisation, that the first phosphorylation is usually, but not invariably, the tyrosine one.
* **Correct, including the number.** Zhao & Zhang 2001 ([DOI](https://doi.org/10.1074/jbc.M103369200), PMID
  11432864): ERK2/pTpY dephosphorylation by MKP3 follows an ordered, distributive mechanism in which phosphotyrosine is dephosphorylated first, and the bisphosphorylated ERK2 is a highly specific substrate with kcat/Km = 3.8 × 10⁶ M⁻¹ s⁻¹. I checked that the SBML
  reproduces this: h₁h₂/(h₋₁+h₂) = 0.045·0.092/1.092 nM⁻¹s⁻¹ = **3.79e6 M⁻¹s⁻¹**. This row is exemplary and
  should be kept.
* **Wrong, twice over.** The row "ERK2 phosphatase specificity — Zhao and Zhang 2002
  [DOI 10.1074/jbc.M111497200] (PMID 12082107)": that DOI is Halaban et al., "Abnormal acidification of melanoma cells induces tyrosinase retention in the early secretory pathway" — nothing to do with ERK —
  and PMID 12082107 is Zhou, Wang, Zhao, Brautigan & Zhang 2002, "The specificity of extracellular signal-regulated kinase 2 dephosphorylation by protein phosphatases", whose DOI is
  [10.1074/jbc.M203969200](https://doi.org/10.1074/jbc.M203969200). Fix: cite Zhou et al. 2002 with its own DOI,
  and drop "Zhao and Zhang 2002".
* **Wrong / unverifiable.** "Schreiber's design review [DOI 10.1007/978-1-62703-968-0_15] (PMID 16957340 is a
  related methods chapter)". PMID 16957340 is Schreiber, Shaul & Gottschalk, "Electrostatic design of protein–protein association rates", Methods Mol Biol 340:235–49, DOI
  [10.1385/1-59745-116-9:235](https://doi.org/10.1385/1-59745-116-9:235). The DOI printed in the report resolves
  to nothing in PubMed. A parenthesis admitting the mismatch is not a citation; cite one chapter with its own
  identifiers or drop the row.
* **Selzer, Albeck & Schreiber 2000** ([DOI](https://doi.org/10.1038/76744), PMID 10876236) is real and relevant:
  charged residues near the interface enhanced the association rate and affinity of TEM1 β-lactamase and BLIP 250-fold with koff unchanged, showing that long-range electrostatics alter kon specifically. It does not state the "1e5–1e6, up to ~1e9" range the row attaches to it; that
  range should be cited to a survey of measured association rates or marked as textbook background.
* **Overstated.** The row "Cellular totals — model uses ERK 500, MEK 50, MKP3 100 nM — Fujioka et al. 2006". The
  Fujioka paper is real ([DOI](https://doi.org/10.1074/jbc.M509344200), PMID 16418172) and does
  quantitate the levels of the signalling molecules and estimate the dissociation constants of Ras·Raf, Raf·MEK and MEK·ERK complexes — but it is from 2006, i.e. two years
  *after* the model, covers Ras/Raf/MEK/ERK and **not MKP3**, and its own framing is that
  a large number of parameters essential for these models were missing and had to be set arbitrarily. It cannot be the source of Markevich's 500/50/100 nM and should be cited, if at all,
  as an independent later measurement of ERK and MEK abundance only.

**Are the constants "Markevich's", and are they measured?** Yes to the first: the SBML is
`Markevich2004_MAPK_orderedElementary` and its lumped parameters match the paper's text — Km1 = (k₋₁+k₂)/k₁ =
50.5 nM vs the paper's 50, Km2 = (k₋₃+k₄)/k₃ = 500 vs 500, k₁cat = k₂ = 0.01 s⁻¹, k₂cat = k₄ = 15 s⁻¹, and the
MKP3 branch reproduces Zhao & Zhang's kcat/Km. No to the second, in the strong form the report uses
("constants are taken from measurements on ERK2, MEK1 and MKP3"). The paper says only that
kinetic constants for the MEK-catalysed reaction were calculated from the time-course data of Burack & Sturgill and Ferrell & Bhatt by nonlinear least squares, and the elementary
constants themselves give the game away: k₋₁ = k₋₃ = h₋₁ = h₋₄ = h₃ = 1.000 s⁻¹ exactly and h₋₃ = h₄ = 0.010
exactly — round placeholders, not measurements. The report's own "Uncertainty" paragraph is nearly right; the
table heading "Measured basis" and the abstract sentence "constants are taken from measurements" are not.
Note also that the model implements the **ordered** mechanism, whereas Markevich's own Fig. 2 treats the random
mechanism as the realistic one for MEK; the report presents the ordered model as "the published dual
phosphorylation model" without saying it is the simplified branch.

---

## 2. What an experimentalist could actually do

The report's in-vitro reconstitution is the wrong first experiment: it needs 5–7 µM of purified MEK1 and ERK2
plus 1–10 µM of a phospho-state-selective, catalysis-silencing complex clamp with a 10⁻⁴ s⁻¹ off-rate, a
continuously regenerated ATP pool over 6–48 h (the model has no ATP variable at all, so the long-period designs
tacitly assume constant ATP for days), stable MKP3 over that time, and a readout that is not itself an ERK
decoy. Realistic alternatives, in order of feasibility:

1. **Test the binder theory on the switch, not on the oscillation.** The same (α, β) framework predicts how a
   slow binder moves the two saddle-node points of the bistable ERK switch, which is a 30-minute experiment with
   a dose–response and a Phos-tag or phospho-MS endpoint, in the regime (Kd nM, µM binder) where reagents exist.
   Oscillation at 20 min is the rarest corner of the parameter space; threshold-and-hysteresis shifts are the
   generic, measurable consequence.
2. **Build the binder from a tunable scaffold, and measure it.** A DARPin, monobody or D-motif peptide against
   free MEK1 or free MKP3, with charge-reversal mutations outside the interface, moves kon over ~2 decades at
   nearly constant koff — the exact knob the theory needs, and the Selzer/Schreiber design route cited in the
   report. SPR gives (kon, koff) per variant, so each reagent can be placed on the (kon, Kd) map before any
   dynamics experiment.
3. **Use the natural slow decoys.** Scaffolds and anchors (KSR1, PEA-15, MP1/p14, and nuclear/cytoplasmic
   anchoring of ERK) hold MEK or ERK in slowly exchanging pools, which is exactly the "slow, abundant, inert"
   decoy the theory wants, with no chemistry required. A titration of a scaffold against ERK-KTR single-cell
   dynamics is the cheapest test of "slow sequestration destabilises the steady state".
4. **Make the fast-binder control the primary readout.** The sharpest, cheapest prediction here is the negative
   one: a conventional fast, tight binder of ERK-PP (any nanomolar antibody or affibody, kon ≈ 1e6) cannot
   produce the effect at any concentration, while a slow-exchange sequestration of the same affinity can. Two
   reagents of matched Kd and different kon, one readout, one prediction — that is a publishable experiment even
   if no oscillation is ever seen.
5. **Change the readout.** Replace the FRET sensor with quenched-flow sampling plus Phos-tag/phospho-MS, or
   calibrate the sensor's own decoy effect by titrating sensor concentration — otherwise the control and the
   perturbation are the same kind of molecule.

---

## 3. Required edits, shortest list

1. Add the decoy-bound protein to every reported total; delete "at realistic totals" from the abstract and from
   the Hopf section, or re-do the search with the constraint applied to the **effective** totals.
2. Rewrite the cell-range paragraph: no design in that window stays in it once XZ is counted.
3. Replace "max attainable kon" by "largest kon found (a lower bound on the supremum)", and add the
   koff ≤ β and XZ ≥ κ·x_X constraints, which are the real statement of the obstruction.
4. Fix the `Mp_MKP3_dep` "never" claim; state the firing/non-firing results as exact over the 1178 grid saddles.
5. Delete the √-law amplitude sentence (and the ratios 1.386/1.357); rest criticality on l1.
6. Fix the two broken citations (Zhou et al. 2002; the Schreiber chapter), demote the Fujioka row, and change
   "Measured basis" to "Basis in the literature, where the model gives one".
7. Say that the model is the *ordered* branch of Markevich's paper, and that four off-rates are exactly 1 s⁻¹.
8. Add the exact Hopf certificate (Hurwitz sign change in rational arithmetic) — it is cheap and it closes the
   report's own "no exact witness" caveat.
9. Say in Prediction A that the readout is itself a decoy, and that the required reagent must discriminate the
   substrate's phospho-state while clamping the enzyme–substrate interface and silencing catalysis.
