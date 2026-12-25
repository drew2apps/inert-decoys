# The decoy theorem (study `decoy-criterion`, round 2)

Independently checked in `decoy-criterion` (checks/decoy-criterion); corrections applied 
(marked [check `decoy-criterion`]). No literature search in this study.
Notation as in REPORT.md: `p`, `r_X` reduced characteristic polynomials of the core and of the core with X clamped;
`p0, p1, r0, r1` their two lowest coefficients; `W = p1 r0 - p0 r1`; binder `X + Z <-> XZ`, `alpha = kon z`,
`beta = kon x_X + koff`; convex parameters `h = 1/x` with fluxes fixed.

## Theorem D (any mass-action network; written proof, elementary)

Let X lie in the support of a conservation law and `p0 r0 < 0`. Put `s* = r0/(r0 - p0)`, which is in (0,1). The point
obtained by multiplying `x_X` by `1/s*` (all fluxes and other concentrations unchanged) is a positive steady state of
the same network for other rate constants, its reduced determinant is zero, and if `p1*` denotes its next coefficient,

 W = (r0 - p0) * p1*.

So if `(r0 - p0) p1* > 0`, the binder with `alpha0 = p0^2/W`, `beta0 = -p0 r0/W` gives a double zero eigenvalue on the
class, and for every small `w > 0` there are binder parameters near `(alpha0, beta0)` with the exact pair `+-i w` (Q4).

Proof. `J = M diag(h)`, so every coefficient of `det(l - J)` is affine in each `h_s`, and setting `h_X = 0` gives the
clamped polynomial (Q1). Along `h_X -> s h_X`: `p0(s) = r0 + s (p0 - r0)`, `p1(s) = r1 + s (p1 - r1)`. `p0(s*) = 0` and
`p1(s*) = (p1 r0 - p0 r1)/(r0 - p0)`. QED.

In words: the sign needed for the low-frequency Hopf curve is decided by an honest fold state of the *core* network.
If folds of the core are ordinary saddle-nodes of a stable branch (`p1* > 0`), then a saddle (`p0 < 0`) that stops
being a saddle when X is clamped (`r0 > 0`) can always be tipped into oscillation by an inert binder on X.

Reading of the hypothesis [check `decoy-criterion`, replaces a misprinted final-value-theorem argument]: `p0 r0 < 0` iff, along the
branch of steady states obtained by injecting species X (which raises every conserved total that contains X), the free
concentration `x_X` decreases (implicit-function derivative `dx_X/d eps = r0/p0`; checked exactly in 3,258 cases).

## Corollary `galois-groups` (NINE and NINE_R; written proof on top of Lemma A5, exact, independently checked)

Lemma A5 (G1 round 2): at a positive steady state, `a6 = 0` implies `a5 > 0`. Hence `p1* > 0` and:

- **At every saddle steady state and for every species X with `a6|_{h_X = 0} > 0`, an inert binder on X gives the
 double-zero point `(alpha0, beta0)` and exact imaginary pairs for all small frequencies.**
- **X = MpE, MpF: this holds at every saddle**, because `a6|_{h_X = 0} > 0` for all parameters
 (NINE: 8 terms, none negative; NINE_R: all 112 negative monomials of `a6` contain both `h_MpE` and `h_MpF`).
- X = ME, MppF (NINE): never by this route. `(h_M + h_E) * d a6/d h_ME - a6|_{h_ME = 0}` has 29 terms, none negative
 (mirror statement for MppF), so `a6|_{h_X=0} > 0` forces `a6 > 0`: at a saddle the clamped determinant is `<= 0`.
- At a stable state with `r0 < 0`: `W < 0`, the low-frequency route is closed.
- The LP certificate of REPORT.md item 6 (Q5) is now only an independent confirmation.

## Conjecture D' (converse) — WITHDRAWN (W) [check `decoy-criterion`, check `stable-core-firing`]

The conjecture ("an inert binder on X gives an imaginary pair only if the core state is a saddle and
`a6|_{h_X=0} > 0`") is **false**. Replacement statement: for NINE and NINE_R, at every saddle and for every X with
`a6|_{h_X=0} > 0`, some inert binder gives an imaginary pair (Corollary D1, proved). At stable core states this also
happens, rarely, for X = MpE and MpF (check `decoy-criterion`: 8 exact counterexamples, 2 in Lean) and for X = Mp, E, F (`checks/stable-core-firing/study` `stable-core-firing`:
29 exact witnesses in total, 23 in Lean). It was never observed for X = ME or MppF, or at saddles with r0 <= 0
(sampling, computed).

Exact decision table (check `decoy-criterion`, 3000 states, x and fluxes 2^U[-s,s]):

| sample | saddle and r0 > 0: fires | all other pairs: fires |
|---|---|---|
| NINE, s = 6 | 3153 / 3153 | 0 / 23,847 |
| NINE_R, s = 6 | 3038 / 3038 | 0 / 23,962 |
| NINE, s = 9 | 3308 / 3308 | 5 / 23,692 (stable core: MpE 2, MpF 3) |
| NINE_R, s = 9 | 3261 / 3261 | 3 / 23,739 (stable core: MpE 1, MpF 2) |

The earlier "13 + 13 misses" do not exist (the round-2 driver was not committed; its table is withdrawn). "At all
double-zero points the other five roots are stable" is **false** in general: 5 of 3,308 (NINE) and 3 of 3,261 (NINE_R)
double-zero points have a positive real root among the other five (check `decoy-criterion` `dz_unstable`). The claims "exactly on the
middle branch of the switch" and "exactly for those species whose free level falls when their total rises" are
withdrawn.

## Equivalent "capacitance" form of the criterion (Q2)

With `T_X(l) = (r_X - p)/(h_X r_X)` (how much X the clamped network releases per unit rise of free X):
`+-i w` is an eigenvalue iff `1 + alpha/(i w + beta) = h_X T_X(i w)`. The binder contributes any value in the open
fourth quadrant, so the condition is `Re T_X(i w) > x_X` and `Im T_X(i w) < 0`. Because the core is Hopf-free for
every `x_X`, the curve `T_X(i w)` never touches the positive real axis for `w > 0`.

## One explicit example (exact; `double_zero_example.json`)

NINE + (MpE + Z <-> MpEZ). Concentrations (M, Mp, Mpp, E, F, ME, MpE, MppF, MpF, Z, MpEZ) =
(1, 1/4, 1, 2, 1, 4, 2, 4, 1, 8, 8); rate constants k1..k8 = (2, 1, 1, 1/4, 1/2, 1/8, 16, 4), kon = 1/148,
koff = 1/74. Then `p0 = -19`, `r0 = 19/2`, `W = 13357/2`, `alpha0 = 2/37`, `beta0 = 1/37`; the extended characteristic
polynomial has the root 0 with multiplicity 6 (four conservation laws plus a double zero) and its other five roots
are stable (Hurwitz minors positive, exact).

## Not done

- No proof of D'. No normal-form (Bogdanov-Takens nondegeneracy) or first-Lyapunov computation; "imaginary pair for
 all small w" is proved, "Hopf bifurcation with a limit cycle" is certified only at the 14 witnesses of REPORT.md.
- That the other five roots are stable at the double-zero point is evidence, not a theorem.
- Theorem D was not tried on other networks (3-site cycle, BioModels switches).
- The ME / MppF statement holds for NINE and NINE_R (check `decoy-criterion`: 464 terms for NINE_R, none negative; check `sign-lemmas-and-witnesses`: in Lean on the
 kernel-computed NINE_R a6).
- No prior-art search, no independent check, no Lean beyond the 14 witnesses.
