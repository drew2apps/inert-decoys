# Which switches can one slow decoy tip into oscillation? (study `index-theorem`)

**Independently checked in `index-theorem`** (`checks/index-theorem/NOTES.md`); check `index-theorem`'s replacement text applied below. status: A Lean, B two independent exact
implementations, C written proof, D computed (D-exact: exact arithmetic, one implementation), W withdrawn.
No literature search in this study (see the reviews for prior art).

Setting as in study `decoy-criterion`: mass action, positive steady state, `J = N diag(v) Y^T diag(h)`, `h = 1/x`. `c` conservation
laws; `p` = reduced characteristic polynomial of `J` (the `c` zero roots removed, degree `d = n - c`, monic). For a
species `X` in the support of a conservation law, `r_X` = reduced characteristic polynomial of `J` with row and
column X deleted (X clamped); it has exactly `c - 1` zero roots and also degree `d`. Inert binder `X + Z <-> XZ`,
`Z` new, `alpha = kon z`, `beta = kon x_X + koff`; earlier Q1: reduced `chi_ext = (l + beta) p + alpha r_X`.
"X fires" = some `(alpha, beta) > 0` gives an eigenvalue pair `+-iw`, `w > 0` (exact decision: Q2 / check `stable-core-firing`).
`nR(q)` = number of roots of `q` with positive real part. `p0, r0` = constant coefficients.

## Bottom line

1. **Theorem N (any network; written proof).** If `p` and `r_X` have no roots on the imaginary axis and
 `nR(r_X) - nR(p)` is not 0 or 1, then X fires. Equivalent form (by parity, since `sign p0 = (-1)^nR(p)` and
 `sign r0 = (-1)^nR(r)`; not stronger): if X does not fire, then `nR(r_X) = nR(p)` when `p0 r0 > 0` and
 `nR(r_X) = nR(p) + 1` when `p0 r0 < 0`. (check `index-theorem`: re-derived; 0 violations in 174,745 exact random (state, X) pairs.)
 **Corollary N1:** at a saddle with one unstable eigenvalue, if clamping X makes the network stable
 (`r_X` Hurwitz), a slow decoy on X gives an imaginary pair.
2. **Regular switches (written proof).** Call a network *regular* if, for all rate constants, it has no imaginary
 eigenvalue pair (Hopf-free), every positive steady state with `p0 = 0` has `p1 > 0`, and some positive steady
 state is stable. **Lemma R:** in a regular network every positive steady state has `nR(p) = 1` if `p0 < 0` and
 `nR(p) = 0` if `p0 > 0`. **Theorem G:** in a regular network, at every saddle, every conserved species X with
 `r0 > 0` (equivalently: injecting X lowers free X) fires, provided `r_X` has no nonzero imaginary root; the
 Theorem D double-zero point and low-frequency imaginary-pair curve exist as well.
3. **One conservation law (written proof).** `r0_X / p0 = l_X k_X / (l . k)`, where `k` spans `ker J` (the direction
 `dx/dT` of the steady-state curve as the total `T` changes) and `l` is the law (check `index-theorem`: 300/300 exact).
 *Corollary (corrected by check `index-theorem`; the earlier "forced iff k not sign-definite" is withdrawn, W, exact counterexample
 `checks/index-theorem/t_Kcex.py`):* for one law with `l >= 0`, some X in supp `l` has `p0 r0_X < 0` iff `k` has strictly mixed
 signs on supp `l`. At an index-1 saddle, `p0 r0 < 0` is necessary for the `nR(r) - nR(p) = -1` route but not
 sufficient (`nR(r) = 2` is possible). Theorem N can also force firing with `p0 r0 > 0` (`nR(r) - nR(p) = +2`), even
 when `k > 0`. In a regular one-law network (`l >= 0`), forced at a saddle iff `r0 > 0` iff `k_X` is opposite in sign
 to `l . k`.
4. **The general claim "every bistable switch with a conservation law can be tipped" is false (exact
 counterexample, written proof + B).** The 3-species network `2S0 -> S0+earlier, 2S1 -> S0+S1, S0+S1 -> 2S0, S0+S1 -> 2S1,
 earlier -> S1, S1+earlier -> 2S0` conserves `S0+S1+earlier`. It has no boundary steady states (its only minimal siphon is
 {S0, S1, earlier}) and three positive steady states in the class (stable, saddle, stable). At the saddle no inert
 decoy on any species gives an imaginary pair; this is decided exactly by two implementations and, per check `index-theorem`, by a
 closed-form proof: for `d = 2`, `Re(p(iw) conj r(iw)) = (p0 - w^2)(r0 - w^2) + p1 r1 w^2`, and at the saddle
 `p0 < 0`, `p1 > 0`, while each `r_X` has `r0 < 0`, `r1 > 0`; so `Re Phi > 0` for every `w`. Rate constants
 (all positive): `k = (203/45056, 2877/4180, 3/55, 17/38, 7/128, 126/11)`. Here `k > 0` (all three species rise with
 the total, even on the middle branch); this is consistent with the absence of the `nR(r) - nR(p) = -1` route, not a
 cause of no-fire (see item 3).
5. check **`sign-lemmas-and-witnesses`'s "no-fire" 3-site saddle is tipped after all (exact, independently checked: study + check `index-theorem`, transversal).** Decoys on E and M1F give
 exact imaginary pairs, with the extended system's other roots stable and `Re dl/dalpha < 0`. There clamping E or
 M1F stabilises the network (`nR(r) = 0`, `nR(p) = 1`), so the pairs are forced by Theorem N. Only the Theorem D route
 fails (`W < 0`: the fold state reached by scaling `x_X` has `p1* < 0`). check `sign-lemmas-and-witnesses`'s JSON statement (no species has
 `r0 > 0` and `W > 0`) stands; only check `sign-lemmas-and-witnesses`'s sentence "no species fires" is withdrawn.
6. **Published Markevich model (exact, independently checked: certificates recomputed independently by check `index-theorem` with identical term counts;
 plus C: Theorem N; check `index-theorem` also proved the (M, MAPKK, MKP3) steady-state chart complete).** At every saddle, for every
 choice of totals, a slow decoy on **M_MKP3** (the dead-end complex), **Mp_MAPKK** or **Mp_MKP3** gives an
 imaginary pair. Both inputs are positivity certificates over all positive steady states:
 - for each of the three clamped networks, all coefficients and Hurwitz determinants H1..H7 of `r_X` have only
 positive coefficients;
 - the core's H1..H7 are positive (check `markevich-no-hopf`, and independently here).

 Theorem N1 then applies. This certifies an **imaginary pair, not a Hopf bifurcation** (transversality and
 stability of the rest are checked only at witnesses). Mp_MKP3_dep is not certified (its H7 has 134 negative
 terms).
7. **Census (exact, independently checked: study + check `index-theorem`, transversal).** All 8 census switches that have a conservation law have a saddle among
 their stored witness points. Every one of those saddles has forced decoys: 35 firing (model, X) pairs, and every
 one is a transversal pair with the rest of the extended spectrum stable. The firing set equals the forced set
 except in BIOMD0000000046 (one extra, non-forced X: coIII). All 35 pairs have `p0 r0 < 0`.
8. **How much binder, how slow (written proof formulas, D numbers).** On the firing set,
 `alpha/beta = |Phi|^2 / |Re Phi|` and `beta/w = |Re Phi| / Im Phi`, with `Phi = p(iw)/r(iw)`. The bound-to-free
 ratio of X exceeds `alpha/beta`, so the bound fraction of X exceeds `kappa/(1 + kappa)`, `kappa = alpha/beta`.
 At the Bogdanov-Takens end `kappa -> |p0/r0| = 1/|dx_X/d eps|`. Across the 35 census pairs the infimum of the
 required bound fraction runs from 9.1% to 96.7% (median 67.1%; computed, reproduced by check `index-theorem`). The infimum needs both
 `w -> 0` (period to infinity) and `kon -> 0` (`koff -> beta`), so the free decoy `z = alpha/kon -> infinity`: the
 binder must be far from saturation and present in excess. Faster oscillations need more binder.

## Statements and proofs

**Theorem N.** Assume X is in the support of a conservation law, `p(iw) != 0` and `r_X(iw) != 0` for all real `w`
(including `w = 0`). If X does not fire, then `nR(r_X) - nR(p) = 0` if `p0 r0 > 0` and `= 1` if `p0 r0 < 0`.

*Proof.* By earlier Q2, X fires iff `Phi(iw) = p(iw)/r_X(iw)` lies in the open second quadrant for some `w > 0`. (Q2 is stated
for the full polynomials, `p(iw)/(iw r_X(iw))`. The reduced form is the same quotient after cancelling `l^c` against
`l * l^(c-1)`.) `Phi` is continuous and nonzero on `[0, inf)`, with `Phi(0) = p0/r0` real and `Phi(iw) -> 1` as
`w -> inf` (both monic of degree `d`). For a monic real polynomial with no imaginary roots, the argument of `q(iw)` grows
by `(pi/2)(nL - nR)` on `(0, inf)`. Hence the continuous argument of `Phi` changes by `pi (nR(r) - nR(p))`.

If `Phi` never enters the open second quadrant, choose its lifted argument `theta` with `theta(0)` in {0, pi}. The
forbidden set is `(pi/2, pi) + 2 pi Z`.
- If `theta(0) = pi`, `theta` stays in `[pi, 5 pi/2]` and must end in `2 pi Z`, so it ends at `2 pi` and the change is `pi`.
- If `theta(0) = 0`, `theta` stays in `[-pi, pi/2]` and ends at 0, so the change is `0`. (Corrected by check `index-theorem`.)

QED.

**Lemma R.** In a regular network, `I = nR(p) - [p0 < 0]` is the same at every positive steady state, so `I = 0`.

*Proof.* Convex parameters `(x, v)` form a connected set (positive orthant times the relative interior of the flux
cone), and every point is a positive steady state for suitable rate constants. Along a path, roots of the monic
`p` move continuously and can change sides only through the imaginary axis. Nonzero crossings are excluded
(Hopf-free). Crossings at 0 happen only where `p0 = 0`, and there `p1 > 0`, so the zero root is simple and
`l = -p0/p1 + O(p0^2)`. (Replacement by check `index-theorem`:) At a point with `p0 = 0`, `p1 > 0` makes 0 a simple root. Nearby it is
the unique root near the axis, it is real, and its sign is `-sign p0`. All other roots stay off the imaginary axis
(Hopf-free). So `nR = (locally constant) + [p0 < 0]` near every point, and `I = nR - [p0 < 0]` is locally constant.
A locally constant function on a connected set is constant. Some positive steady state is stable, so `I = 0` there.
QED.

**Theorem G.** In a regular network, let `p0 < 0` and X be conserved with `r0 > 0`, `r_X` with no nonzero imaginary
root. Then X fires; moreover `W = p1 r0 - p0 r1 > 0`, so the earlier double-zero point and low-frequency pairs exist.

*Proof.* In convex parameters every coefficient of `p` is affine in `h_X`. Scaling `h_X -> s h_X` (`x_X -> x_X/s`, all
fluxes and other concentrations fixed) gives positive steady states of the same network with
`p_s = r_X + s (p - r_X)` (Theorem D proof). For small `s > 0`, `p0(s) > 0`, so `nR(p_s) = 0` by Lemma R. Roots of
`r_X = lim p_s` lie in the closed left half-plane, and by hypothesis (and `r0 != 0`) none is on the axis, so
`nR(r_X) = 0`. At the saddle `nR(p) = 1` (Lemma R), so `nR(r) - nR(p) = -1` and Theorem N gives firing. The fold state
`s* = r0/(r0 - p0)` is a positive steady state with `p0 = 0`, so `p1* > 0` by regularity and
`W = (r0 - p0) p1* > 0` (Theorem D). QED.

`r0 > 0` at a saddle is check `decoy-criterion`'s corrected reading: `dx_X/d eps = r0/p0 < 0` for an injection `eps` of X.

**Lemma K (one law).** If `c = 1`, `l` the law and `k` spans `ker J`, then `adj(J) = kappa k l^T` for some
`kappa != 0` (when `p0 != 0`). Hence `p0 = (-1)^(n-1) kappa (l . k)`, `r0_X = (-1)^(n-1) kappa k_X l_X`, and
`r0_X/p0 = l_X k_X/(l . k)`. Along the steady-state curve with total `T`, `dx/dT = k/(l . k)`.

*Proof.* `J` has rank `n - 1` when `p0 != 0`. The adjugate of a corank-1 matrix is a multiple of (right kernel)
times (left kernel). The coefficient of `l` in `det(l - J)` is `(-1)^(n-1)` times the sum of principal
`(n-1)`-minors, which is `trace adj J`. `r_X`'s constant term is `det(-J_(-X)) = (-1)^(n-1) adj(J)_XX`. QED.

So, for `l >= 0`, there is a conserved X with `p0 r0 < 0` iff some `k_X` (X in supp `l`) has sign opposite to
`l . k`. Whether such an X fires at a saddle is decided by Theorem N, not by this sign alone (see item 3; check `index-theorem`
counterexample). `r0` here is the unstripped constant term (0 when `l_X = 0`).

**Reading of the hypotheses.**
- NINE and NINE_R are regular: Hopf-free (earlier, all rates), Lemma A5 (`a6 = 0 => a5 > 0`; Lean for NINE, B for
 NINE_R), and stable states exist. So Theorem G re-proves Corollary D1 in index form: every NINE saddle has
 exactly one unstable eigenvalue, and every species with `r0 > 0` fires (MpE and MpF always do).
- The 3-site cycle is not regular (it has Hopf points). At check `sign-lemmas-and-witnesses`'s saddle Theorem D's route fails because `W < 0`,
 i.e. the fold state has `p1* < 0`, which violates the fold clause of regularity directly (check `index-theorem`). Theorem N still
 applies state by state.

## Kill tests (written before the runs) and outcomes

| id | test | outcome |
|---|---|---|
| KG1 | Theorem N: `nR(r) - nR(p)` not in {0, 1} but X does not fire | **0 violations**: NINE 300, NINE_R 300, nsite3 300, ONE 300, Markevich (all rates) 300, BIOMD 046/539/870 600 states; random conservative networks 16,000 + 160,000 states; census saddles |
| KG2 | a saddle where no decoy fires (any frequency) | **found.** Random conservative networks: 139 of 397 saddles (networks with boundary steady states). Restricted to networks with no boundary steady states (siphon criterion): 2 of 145 saddles, both in one 3-species network; verified (item 4) |
| KG3 | check `sign-lemmas-and-witnesses`'s 3-site no-fire saddle really has no firing decoy | **fails**: E, M1F (forced, transversal, rest stable) and M1E (not forced; rest unstable) fire |
| KG4 | Markevich published: some clamped `r_X` not Hurwitz at some state | 3 species pass (all-positive certificates); the other 8 have negative coefficients, so no claim for them |
| KG5 | fast decision (flint, arb root isolation) vs check `stable-core-firing`'s Sturm route | agree at every point compared (check `sign-lemmas-and-witnesses` saddle, both KG2 cases) |

Survey tables (`survey_*.json`): in NINE, NINE_R and Markevich (all rates), the decoy fired at a saddle exactly
when `nR(r) = 0` (`dR = -1`), and never at a stable state in these samples. check `decoy-criterion` and C show that stable firing exists
but is rare.

## Not done

- Lemma R/Theorem G need regularity for **all** rate constants. Markevich (all rates) is not regular: it has Hopf
 points (E2). Item 6 therefore uses direct certificates at the published constants instead.
- Item 6 certifies an imaginary pair, not a Hopf bifurcation with the rest stable. Transversality and stability of
 the rest are checked only at witnesses.
- No characterisation of which one-law switches have mixed-sign `k` at every saddle.
- No Lean. Item 6's clamped certificates have one implementation; the steady-state parametrisation is check `markevich-no-hopf`'s.
- No prior-art search for Theorem N (Nyquist / argument-principle reasoning about clamping is standard in control
 theory; the specific statements here were not searched).

## Files

`gfast.py` (exact decision with python-flint; RHP counts by arb isolation; end-to-end binder check, transversality),
`glib.py` (check `stable-core-firing` Sturm route), `g_check.py`, `g_nofire2.py` (KG3), `g_survey.py` (KG1), `g_random.py` (KG1/KG2),
`g_cex.py` (KG2 verification: both decisions, kernel vector, all steady states in the class), `gsiphon.py`,
`g_census.py` (item 7), `g_mk.py` (item 6), `g_seq.py` (item 8), and the JSON outputs. `ci.sh` reruns the core
checks.

## CLAIMS.md rows

See `CLAIMS.md` rows 109 onward, which use check `index-theorem`'s status.
