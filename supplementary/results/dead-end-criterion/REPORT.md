# earlier study `dead-end-criterion`: a root-locus criterion for dead-end imaginary-axis crossings (Hopf candidates), and a first look at ERK/MKP3 constants

Independently checked in `no-hopf-irreversible-lean-and-dead-end` ; check `no-hopf-irreversible-lean-and-dead-end` replacement text applied . status: A Lean, C written proof
(unreviewed), D computed, E quoted. Nothing is claimed as new; "not found in sources read" only where said.

## Bottom line
1. **Theorem D1 (written proof, short proof below).** Take a network N0 at a positive steady state x0 with characteristic polynomial
 p (degree s, on its class). Add X + Y <-> D at fixed affinity, speed w, pool D*. The augmented characteristic polynomial is
 exactly q_w = lam p(lam) + w r(lam), where r has degree s and leading coefficient 1/X + 1/Y + 1/D*. (Reading r as the characteristic
 polynomial of N0 with D in rapid equilibrium is asserted, not proved, and not used by the criterion; check `no-hopf-irreversible-lean-and-dead-end`.) Assume p(0) != 0, r(0) != 0 and that neither p nor r has a root on the imaginary axis. Let n_0 = #RHP(p) +
 [r(0)/p(0) < 0] and n_inf = #RHP(r). Then q_w has no zero root for w > 0, #RHP(q_w) = n_0 for small w and n_inf for
 large w, n_0 = n_inf (mod 2), and **if n_0 != n_inf some w* > 0 gives a purely imaginary pair +-i omega*, omega* > 0**
 (an imaginary-axis crossing). Corollary: base saddle (one real unstable root) + r(0) > 0 + r Hurwitz => for small w two
 roots in the RHP, for large w none, so some pair crosses the imaginary axis from right to left (a Hopf bifurcation if
 the crossing is simple and transversal; check per point). Setting: X != Y are species of N0 and D is a new species.
 F2's V4 point reproduces exactly this (p has 1 RHP root, n_0 = 2, n_inf = 0, crossing at w ~ 299; `check_v4.py`; check `no-hopf-irreversible-lean-and-dead-end` isolated it exactly in
 (298.95883777, 298.95883855), omega = 27.7204).
2. **Explains F1's table (computed).** On NINE and NINE_R (1500 sampled states each, ~410 saddles), the criterion fires at
 *every* saddle for Mp+E, Mpp+E, M+F, Mp+F, at some saddles for E+F, M+Mp, M+Mpp, Mp+Mpp, and **never** for M+E or Mpp+F:
 exactly F1's 8/10 split. For NINE this is exact: r(0) = p(0)/D* - g(0); g(0) has all coefficients negative for the four
 "always" kinds (so every saddle has G(0) > 0), and for M+E (resp. Mpp+F) the identity
 (1/M + 1/E) p0 + (h_M + h_E + h_ME) h_MpE h_MpF Q (all 29 coefficients positive, LP + exact check, `d1_lp_ME.py`)
 shows g(0) > 0 at every saddle, so r(0) < 0 for every D*: this route to a crossing is closed (not a proof that no crossing exists;
 with r(0) < 0 and p0 < 0, n_0 = 1 and n_inf = 3 is not excluded, check `no-hopf-irreversible-lean-and-dead-end`).
3. **One-site cycle (computed):** ONE/ONE_R have no saddle; the criterion never fires with one dead end (consistent with F1's
 exact exclusion). Of the first dead ends, only E+F creates saddles, and on ONE+[EF] the criterion fires for all 5 second
 dead ends; on ONE+[X], X != EF, it fires only for second dead end E+F. Same split as F1's two-dead-end table.
4. **3-site cycle (computed, exploration):** with one dead end the criterion holds at a larger fraction of sampled states
 (e.g. M0+F 41% vs NINE's M+F 28%), and the end-kinds M0+E, M3+F also fire (they never do on NINE). "Easier" only in
 this sampling sense.
5. **ERK2/MEK1/MKP3 constants (D2, computed floats, one implementation):** with Markevich et al. 2004's Michaelis constants
 (quoted, E) and an M+F dead end (MKP3 bound non-productively to unphosphorylated ERK2), imaginary-axis crossings
 (Hopf points as float-located; l1 not computed) exist; the one with
 the smallest totals found: ERK 1.6 uM, MEK 0.39 uM, MKP3 1.1 uM, dead-end Kd 10 nM, dead-end on-rate 1e5 /M/s, period
 ~46 min. These crossings need a slow dead-end exchange (on-rate <= 1e5-1e6 /M/s) and tight binding (Kd <= ~100 nM in most
 hits). Not certified exactly; dead-end kinetics are scanned, not measured.

## `galois-groups` statement and proof (written proof, reviewed by check `no-hopf-irreversible-lean-and-dead-end`)
Setting: mass action; (x0, D*) is a steady state of N_w for all w (k+ = w/(X0 Y0), k- = w/D*); D a new species, so the
class has dimension s + 1. J(w) = J0 + w u z^T with u = e_D - e_X - e_Y, z = e_X/X + e_Y/Y - e_D/D*. Block structure of J0
(D decoupled at w = 0) and the matrix determinant lemma give q_w = lam p + w r with r = p (1/D* - G), G(lam) =
lam z_o^T (lam I - J_o)^{-1} u_o (a polynomial ratio; r is a polynomial of degree s with leading coefficient 1/X + 1/Y + 1/D*).
G(0) = d ln(X Y) of the steady-state response to withdrawing one X and one Y from the totals.
Hypotheses: p(0) != 0, r(0) != 0 (r(0) = p(0)/D* - g(0) vanishes at D* = p(0)/g(0) when p(0) and g(0) share a
sign, e.g. at the M+F saddles, so it is a real hypothesis), and p, r have no imaginary-axis roots.
Proof of the criterion: q_w(0) = w r(0) != 0 for w > 0, so roots cross the imaginary axis only at +-i omega, omega > 0.
As w -> 0+, s roots tend to those of p and one root is -w r(0)/p(0) + O(w^2); as w -> inf, s roots tend to those of r and
one root ~ -w (1/X + 1/Y + 1/D*). Roots depend continuously on w, so #RHP changes from n_0 to n_inf only through imaginary
crossings. Parity is fixed by sign q_w(0), so n_0 = n_inf mod 2. (Needs p(0), r(0) != 0 and no imaginary roots of p, r.)
Genericity (simple pair, transversal crossing) and l1 are not part of the statement: check per point (Liu / F2 tools).

## Files
d1lib.py (polynomials p, r, counts), check_v4.py, d1_scan.py + out_*.txt + d1_scan_*.json, d1_exact_g0.py (exact g0 signs,
NINE; NINE_R run stopped unfinished), d1_lp_ME.py (exact certificate), d1_three.py, d2_erk.py + d2_MF.json, out_d2_*.txt
(TRAPK run partial, TRAP not run). Scan "w-scan confirmed" counts below 20/20 are grid/float limits of the check, not
counterexamples.

## Sources read (`criticality`)
- Markevich, Hoek, Kholodenko 2004, J Cell Biol 164:353, doi:10.1083/jcb.200308060 (PMC full text; Fig. 3 legend constants).
- Zhou & Zhang 2001, JBC 276:32382, doi:10.1074/jbc.M103369200 (abstract only: kcat/Km 3.8e6 /M/s, ordered distributive).
- Burack & Sturgill 1997, Biochemistry 36:5929, doi:10.1021/bi970535d (abstract: MEK1 on ERK2 is nonprocessive).
- Flint et al. 1997, PNAS 94:1680, doi:10.1073/pnas.94.5.1680 (abstract: PTP1B D181A substrate trap; no rate constants).
- Liu et al. (PMC1459354, ERK2-MKP3 KIM structure): KIM peptide Kd 44 uM; no full-length MKP3-ERK2 Kd found in sources read.

## Not done / caveats
Corrected (check `no-hopf-irreversible-lean-and-dead-end`): Markevich's own elementary model has the binding. Its Scheme 2 has M + MKP3 <-> M-MKP3 (reversible
product release), and BIOMD0000000026 as extracted in this project (`data/extraction.json`) has M + MKP3 -> M_MKP3 at
0.0011 /nM/s (1.1e6 /M/s) and M_MKP3 -> M + MKP3 at 0.086 /s (Kd about 78 nM). These are model constants (the paper's
supplement was not read), and in Markevich the complex is also fed by catalysis, so it is not a pure dead end; they sit
at the edge of the D2 window (on-rate <= 1e5-1e6, Kd <= ~100 nM). study `markevich-rebinding` tests this. Other D2 gaps (check `no-hopf-irreversible-lean-and-dead-end`):
on-rates set as kappa*max(kcat/Km) for all four steps, whereas the BioModels model has distinct values (0.02, 0.032,
0.045, 0.01 /nM/s); the ~46 min period is set by the assumed dead-end off-rate; ERK 1.6 uM and MKP3 1.1 uM are
assumptions (Markevich Fig. 5 uses ERK 1 uM, MKP3 up to a few hundred nM); base model is ordered, Markevich's MEK
order is random. Prior art (check `no-hopf-irreversible-lean-and-dead-end` quick search): close relatives exist, cite Banaji 1706.00684 and 1906.09070,
Banaji-Boros-Hofbauer 2312.12897, and Marrone-Sepulchre-Ventura 2023 (bistable module in a negative loop); the
root-locus argument itself is standard; not claimed new. trap-mutant variants were
only partly scanned; l1 (criticality) at the ERK points not computed; Hopf points are float-located, not certified; the
Michaelis-to-elementary conversion assumes equal on-rates. Reviewed by check `no-hopf-irreversible-lean-and-dead-end` (holds with gaps; fixed in wording above). Nothing sent to anyone.
