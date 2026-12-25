# study `decoy-criterion` — the inert binder (decoy) as an exact Nyquist problem

Independently checked in `decoy-criterion` (checks/decoy-criterion); check `decoy-criterion` corrections applied in
 (marked [check `decoy-criterion`]). Original note: before review, no independent checks had read
the proofs. No literature search was done in this study ("not checked", not "not found"). status: A Lean kernel,
B exact + independent check, C written proof, D computed, E quoted.

## Bottom line

**Round 2: see THEOREM.md.** The low-frequency condition `W > 0` follows from Lemma A5 for every species and for
both NINE and NINE_R (general Theorem D), the ME / MppF exception is certified for NINE, and the sampled picture is an
exact dichotomy (fires iff saddle and clamped determinant positive). Items below are round 1.

1. **Formula (Q1, written proof + exact checks).** For any mass-action network at a positive steady state and one inert
 binder `X + Z <-> XZ` (Z new), the characteristic polynomial of the extended system is
 `chi_ext(l) = l * [ (l + beta) p(l) + alpha * l * r_X(l) ]`, with `alpha = kon*z`, `beta = kon*x_X + koff`,
 `p` the characteristic polynomial of the core Jacobian and `r_X` that of the Jacobian with row/column X deleted.
 In convex parameters `r_X` is `p` with `h_X = 1/x_X` set to zero (divided by `l`): clamping X = infinite pool of X.
 Every `(alpha, beta) > 0` is realised by some `(kon, koff, Z_tot)` without touching the core rate constants.
2. **Criterion (Q2, written proof, reviewed; holds with the hypotheses below) [check `decoy-criterion`].** Let `w > 0` with `r_red(iw) != 0`.
 Then `+-i w` are eigenvalues of the extended Jacobian for some `alpha, beta > 0` iff
 `Phi(iw) = p_red(iw)/r_red(iw)` lies in the open second quadrant. The pair `(alpha, beta)` is then unique:
 `beta = w * (-Re Phi) / Im Phi`, `alpha = Im Phi * (beta^2 + w^2) / w`. This gives an eigenvalue pair; it does not
 by itself give a Hopf bifurcation. If `p(iw) = r_X(iw) = 0`, every binder gives `+-i w`. For rational `w` the
 values are rational, so imaginary pairs of decoy systems can be written down exactly.
3. **Fast binders cannot do it (Q3, written proof).** For a binder in rapid equilibrium with buffering ratio `kappa`,
 the limit polynomial is `p + kappa*l*r_X = (1 + kappa) * p[x_X -> (1 + kappa) x_X]`: the core polynomial at
 another positive steady state. A Hopf-free core stays Hopf-free in the limit. Uniformity [check `decoy-criterion`, written proof,
 independent check proof not yet re-reviewed]: for every core state and every `kappa != -p0/r0` there is `beta_bar` with no
 imaginary eigenvalue for `beta >= beta_bar` (`alpha = kappa*beta`); the bound is not uniform as
 `kappa -> -p0/r0`. "Hopf-free" is written proof for NINE and quoted (Vassena, quoted) / C (study `no-hopf-reversible-certificate`) for NINE_R. This
 explains check `inert-binder-certified-hopf`'s "slow exchange required".
4. **Explicit Hopf curve from a double-zero point (Q4, written proof; algebra exact, independently checked by check `decoy-criterion`).** X must lie in the support of
 at least one conservation law [check `decoy-criterion`]. With reduced polynomials, `p0 = p(0)`,
 `r0 = r_X(0)`, `W = p1*r0 - p0*r1`: if `p0*r0 < 0` and `W > 0`, then `alpha0 = p0^2/W`, `beta0 = -p0*r0/W` give a
 double zero eigenvalue, and for every small `w > 0` there is an exact imaginary pair with
 `(alpha, beta) -> (alpha0, beta0)`.
5. **Exact witnesses, kernel-checked (kernel-checked for steady state + imaginary pair).** One exact rational Hopf point for
 each of X = M, Mp, Mpp, E, F, MpE, MpF, on NINE and on NINE_R (14 points). Lean core, `decide +kernel`, no axioms:
 14 theorems, 4 forged certificates refused, 3.7 s. Exact in python as well: Q1 identity, `(l^2 + w^2) | chi_ext`,
 all other roots stable (Liu), transversality number nonzero.
 [check `decoy-criterion`] Scope: the Lean theorem is about the given integer matrices (positive fluxes with N·fl = 0, positive x,
 J(u+iv) = iw(u+iv), u != 0); that N and Yt are NINE/NINE_R + binder was checked in Python (14/14) and pinned in
 check `decoy-criterion`'s `CheckConverse.lean`; study `sign-lemmas-and-witnesses`/check `sign-lemmas-and-witnesses` add the rest-stable and transversality checks in Lean. All 14 witnesses
 are at saddle cores.
6. **Every bistable NINE can be tipped (Q5, exact, independently checked exact + C).** For X = MpE and X = MpF, `r_X(0) > 0` for all
 parameters (8 terms, none negative) and an exact certificate `Q*V = P + (-B)*S` (all coefficients nonnegative;
 Q of degree 3; found by LP, verified twice in exact arithmetic) shows `W > 0` at every saddle. With Q4:
 **at every saddle steady state of NINE, for every choice of rate constants, an inert binder of MpE (or of MpF)
 with `alpha0 = a6^2/W`, `beta0 = -a6*r0/W` gives a double zero eigenvalue, and nearby binder parameters give
 exact imaginary pairs `+-i w` for all small `w > 0`.** Not shown in general: that the pair is simple, that the
 other roots are stable, transversality, criticality (all true at the certified witnesses).
7. **Where it works and where it does not (computed, sampling).**

| X | NINE: fires at stable / saddle states (of 2149 / 851) | NINE_R (of 2187 / 813) | low-frequency signs at saddles |
|---|---|---|---|
| M | 0 / 199 | 0 / 199 | r0 > 0 at 26%, then always W > 0 |
| Mp | 0 / 202 | 0 / 182 | 23% |
| Mpp | 0 / 223 | 0 / 193 | 24% |
| E | 0 / 377 | 0 / 399 | 48% |
| F | 0 / 421 | 0 / 412 | 49% |
| MpE | 0 / 820 | 0 / 791 | **NINE: r0 > 0 always and W > 0 at every saddle (exact, Q5)**; NINE_R: 1010 of 1010 sampled saddles |
| MpF | 0 / 820 | 0 / 787 | same as MpE |
| ME | 0 / 0 | 0 / 0 | r0 < 0 at every sampled saddle |
| MppF | 0 / 0 | 0 / 0 | r0 < 0 at every sampled saddle |

 ONE and ONE_R (one-site cycle): the criterion never fires (0 of 3000 states, all six species).

 Reading [check `decoy-criterion`, replaces the withdrawn reading]: the sampled table above is float evidence and is superseded.
 Under an exact decision procedure (check `decoy-criterion` `t_dich.py`), every (saddle, r0 > 0) pair fires (12,760 of 12,760), and
 at stable core states the criterion also fires, rarely, for X = MpE and MpF (8 exact check `decoy-criterion` counterexamples at
 concentration/flux span 2^9; 29 exact in check `stable-core-firing` incl. Mp, E, F). **Withdrawn (W):** "the decoy oscillator lives only
 on the unstable middle state", and "at a stable core state no inert binder to any species gave an imaginary pair".
 Nothing was found for ME and MppF (computed).

## Statements and proofs

Setting: `J = N diag(v) Y^T diag(h)`, `h = 1/x`, `p(l) = det(l - J)`, `J^X` = J without row/column X,
`r_X(l) = det(l - J^X)`. Extension: species Z, XZ; steady states `(x, z, xz)` with `kon x_X z = koff xz`, any `z > 0`.

**Q1.** Eliminate Z by its conservation law (this gives the factor `l`). The remaining Jacobian is
`[[J - alpha e e^T, beta e], [alpha e^T, -beta]]`, `e = e_X`. Schur complement on the last coordinate:
`det = (l + beta) det(l - J + alpha (l/(l + beta)) e e^T) = (l + beta) p + alpha l r_X` (matrix determinant lemma;
`e^T adj(l - J) e = r_X`). Column X of `l - J` is `l e_X - h_X M e_X`, so `p = l r_X - h_X D_X` with `D_X` free of
`h_X`: `r_X = p|_{h_X = 0} / l`. Realisability: given `alpha, beta > 0` take any `kon < beta/x_X`,
`koff = beta - kon x_X`, `z = alpha/kon`.

**Q2.** `(iw + beta) p(iw) + alpha iw r_X(iw) = 0` iff `Phi(iw) = -alpha/(iw + beta) = (-alpha beta + i alpha w)/(beta^2 + w^2)`.
The right side runs over exactly the open second quadrant as `(alpha, beta)` runs over the positive quadrant, bijectively.

**Q3.** `p + kappa l r_X = (1 + kappa) l r_X - h_X D_X = (1 + kappa) (l r_X - (h_X/(1 + kappa)) D_X)`, and
`chi_ext / (l beta) -> p + kappa l r_X` as `beta -> infinity` with `alpha/beta = kappa`. The convex-parameter point
`(v, h with h_X/(1 + kappa))` is a positive steady state of the core for suitable rate constants. (Statement about the
limit polynomial; uniformity for large finite beta is not proved.)

**Q5.** `a5, a6` are affine in each `h_s`. Write `a6 = A + h_X B`, `a5 = C + h_X D`; then `r0 = A`, `r1 = C` and
`W = a5 r0 - a6 r1 = h_X (D A - B C) = h_X V`. For X = MpE (`h_X = h2`) and X = MpF (`h4`): `A` has 8 positive
terms, and `Q V = P + (-B) S` with `Q, P, S` having nonnegative coefficients and `Q, P != 0`
(`cert_W_h2.pkl`: Q 18, S 366, P 2038 terms; `cert_W_h4.pkl`: 15, 305, 1768). At a saddle `A + h_X B < 0`, so
`B < 0`, so `V > 0`. `verify_cert_W.py` rebuilds `a5, a6` from the 9x9 Jacobian with sympy and rechecks.
Lower multiplier degrees (0, 1, 2) are infeasible.

**Q4.** If X is in the support of a conservation law, `p = l^c p_red`, `r_X = l^(c-1) r_red`, and
`Phi = p_red/r_red = p0/r0 + i w W / r0^2 + O(w^2)`, which is in the open second quadrant for small `w > 0` iff
`p0/r0 < 0` and `W > 0`. Insert into Q2 and let `w -> 0`.

## Kill tests (written before the runs) and outcomes

| id | test | outcome |
|---|---|---|
| KQ1 | `chi_ext` from the reactions of the extended network equals the Q1 formula exactly | passed, 14 of 14 witnesses |
| KQ2 | `(l^2 + w^2)` divides `chi_ext`; rational `u, v` with `J u = -w v`, `J v = w u` | passed, 14 of 14; also in Lean |
| KQ3 | first driver used stable core states only | 0 hits for every species: this is how the saddle-only pattern was found |
| KQ4 | exact witness for every species of NINE | **failed for ME and MppF** (criterion never fires); passed for the other seven |
| KQ5 | ONE / ONE_R | never fires |

## Not done

- (Round 2 additions and their gaps are listed in THEOREM.md.)
- check `inert-binder-certified-hopf`'s 11 certified points were not re-derived with this method; the dead-end case (earlier D1) was not redone.
- No first Lyapunov coefficient, no check that the double-zero point is a nondegenerate Bogdanov-Takens point.
- No proof that the criterion never fires at stable states, for ME/MppF, or for the one-site cycle (sampling only).
- Q5 is for NINE only; the NINE_R analogue was not attempted. Q5 is not in Lean.
- NINE_R: sign patterns of `r_X(0)` for MpE/MpF were computed by check `decoy-criterion` (128 terms, all positive) and checked in Lean on
 the kernel-computed a6 by study `sign-lemmas-and-witnesses`/check `sign-lemmas-and-witnesses`.
- No prior-art search; no independent check; CLAIMS.md not edited.
- Goals G3-G9 of brief were not started. G4 (Lean for NINE_R) untouched.

## Files

`qlib.py`, `q_run.py` (driver; `--write` writes `witness_<NET>.json`), `signs_NINE.json` (exact sign patterns of
r0, r1, W), `gen_lean.py`, `HopfWitness.lean`, `lean_build.log`, `cert_W_h2.pkl`, `cert_W_h4.pkl`, `verify_cert_W.py` (20 s; also checks the ME / MppF identities), `THEOREM.md`,
`cert_never_h1.pkl`, `cert_never_h3.pkl`, `double_zero_example.json`.
Run: `python q_run.py NINE 3000 1 --write` (8 s); `python3 gen_lean.py NINE:Mpp ... > HopfWitness.lean; lean HopfWitness.lean`.

## Proposed CLAIMS.md rows (not applied)

| claim | status |
|---|---|
| Q1 formula and `r_X = p|_{h_X=0}/l` | C, exact checks at 14 points |
| Q2 quadrant criterion | C |
| Q3 fast-binder limit is a core polynomial | C |
| Q4 double-zero point and low-frequency Hopf curve | C |
| 14 exact Hopf witnesses (7 species x NINE, NINE_R): steady state + imaginary pair | A (Lean, no axioms) |
| same 14: other roots stable, transversal | D-exact (one implementation) |
| Q5: at every NINE saddle, binder of MpE or MpF gives a double-zero point and low-frequency imaginary pairs | B (exact certificate, two implementations) + C (Q4) |
| never fires at stable states / for ME, MppF / on ONE | D (sampling), conjecture |
