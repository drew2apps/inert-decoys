# study `stable-core-firing`: the converse of the decoy theorem (Conjecture D')

Independently checked in `stable-core-firing` (checks/stable-core-firing);
check `stable-core-firing` corrections applied (marked [check `stable-core-firing`]).
counterexamples this study re-verified with its own code.
status: A Lean kernel (`decide +kernel`, no `native_decide`, no axioms), B exact and checked by two implementations,
C written proof, D computed/sampled. No literature search was done in this study.

Notation as in `../decoy-criterion/THEOREM.md`: `P = p_red` (reduced core characteristic polynomial, degree 6),
`R = P|_{h_X = 0}`, `D = dP/dh_X` (both free of `h_X`, since every coefficient is affine in `h_X`), so
`P = R + h_X D`. `b_k, d_k` are the coefficients of `R, D`; `b6 = r0`. At `l = i w`, `u = w^2`:
`R2 = |R|^2`, `G1 = Re(D conj R)`, `K1 = Im(D conj R)/w`.

## Bottom line

1. **Conjecture D' is false (kernel-checked + B).**
 - An inert binder can create an exact imaginary pair at a **stable** core steady state, for
 X = Mp, E, F, MpE and MpF, on both NINE and NINE_R.
 - This study has 21 exact witness entries (`cex_*.json`) plus check `decoy-criterion`'s 8, 29 in all [check `stable-core-firing`: not "20 + 8"]; 13 of the study's
 are also checked in Lean, and item 2 lists them by species. check `stable-core-firing` rebuilt all 29 from the reactions with its own
 code and confirmed genuine transversality (Re dλ/dz != 0) for each.
 - Each witness is checked two ways:
 - **In the Lean kernel** (`CexWitness.lean`): the extended network's imaginary pair, then the core at the same state,
 built from the same integer data (steady state, Berkowitz characteristic polynomial, exactly 3 zero coefficients,
 the other 7 > 0, Hurwitz determinants H1..H6 > 0).
 - **By an independent sympy re-derivation** (`verify2.py`), from the reaction lists, which also checks that all
 rate constants are positive, that the other extended roots are stable, and that the pair is simple. [check `stable-core-firing`] In `verify2.py`, "transversal" means only "the pair is simple"; transversality
 proper (Re dλ/dz != 0) was checked by check `stable-core-firing`.
 - The witnesses agree with check `decoy-criterion`'s refutation. check `decoy-criterion`'s 8 counterexamples were re-verified here by both routes
 (`check_converted.json`, `CheckCheck.lean`, `verify2.log`).
 - Not refuted: X = M and Mpp (no stable-state firing found), and X = ME and MppF (no firing found at any state).
2. **Exact witnesses by species (all at stable cores, all rates positive).**

 | net | X | omega | core state vs fold | source |
 |---|---|---|---|---|
 | NINE | MpE | 1/40, 1/48, 1/54 | h_X/t_f = 0.13-0.54 | `cex_nice_NINE_MpE.json` (powers of 2) |
 | NINE | MpF | 1/60 ... | no fold on the h_X line (d6 > 0) | `cex_nice_NINE_MpF.json` |
 | NINE | E | 1/564, 1/16 | h_X/t_f = 0.997-0.9997 | `cex_bt_NINE_E.json` |
 | NINE | F | 1/564 | mirror of E | `cex_mirror_NINE_F.json` |
 | NINE | Mp | 1/181 | no fold (d6 > 0) | `cex_NINE_Mp_cand_NINE_Mp_11.json_0.json` |
 | NINE_R | MpF | 1/206, 1/4 | h_X/t_f = 0.98, 0.11 | `cex_nice_NINE_R_MpF.json` |
 | NINE_R | E, F | 613/3 | 0.992 | `cex_NINE_R_E_...`, `cex_mirror_NINE_R_F.json` |
 | NINE_R | MpE | 14/15 | no fold | `cex_NINE_R_MpE_...` |
 | NINE_R | Mp | 6/163 | no fold | `cex_NINE_R_Mp_...` |

 - At these witnesses the binder holds 92.5%-99.9998% of X [check `stable-core-firing`].
 - Three mechanisms occur:
 - near the fold (the low-frequency branch leaving the double-zero point on the stable side, item 4);
 - well below the fold;
 - on lines `h_X -> infinity` with no fold at all, where the core is stable for every `h_X`.
3. **Root-locus form and exact decision procedure (written proof proof, exact implementation).** `h_X` enters `P` only
 through `h_X D`, so it can be eliminated:
 - **Statement [check `stable-core-firing` replacement].** Let X lie in a conservation law, `w > 0` and `R(iw) != 0`. Some inert binder
 gives `+-iw` iff `K1(w^2) > 0` and `R2(w^2) + h_X G1(w^2) < 0`. (If `P(iw) = R(iw) = 0`, every binder does. This
 needs a core imaginary eigenvalue, which is excluded for NINE (written proof) and only quoted for NINE_R.) On each `h_X`
 line the firing set is an open ray.
 - **Proof.** `Phi = P/R`, so `Re(P conj R) = R2 + h_X G1` and `Im(P conj R) = h_X w K1`. The rest is Study Q's Q2.
 - **Consequence for each fixed state of the other variables.** The set of `h_X` that fire is
 `h_X > inf { R2/(-G1) : K1 > 0, G1 < 0 }`. The stable core states on the line are `{h_X : P Hurwitz}`; for NINE
 this is `{a6 > 0}`, i.e. `h_X < t_f = -b6/d6` if `d6 < 0`; all `h_X` if `b6 > 0` and `d6 >= 0`; and
 `h_X > t_f` if `b6 < 0 < d6` [check `stable-core-firing`: this last case was omitted; it carries stable states for every species except
 MpE and MpF, e.g. 61 of 150 exact NINE states for ME and for MppF]. Uses NINE's no-imaginary-eigenvalue theorem
 and Lemma A5.
 - **Stable-state firing region (exact).** `P` is Hurwitz and `exists u > 0: K1(u) > 0, R2(u) + h_X G1(u) < 0`.
 - **Implementation.** `c_decide.py` decides this exactly [check `stable-core-firing`: except at exact fold states `a6 = 0` or
 `a6(2h_X) = 0`, where the original `red` stripped the fold zero and reported `core_stable = True` in 222 of 222
 fold states; fixed by stripping exactly c = n - rank N zeros]: it isolates the real roots of `K1 * Q` with rational
 intervals and tests one rational point per cell. It agrees with every witness (28 of 28 fire, all at Hurwitz-stable cores; check `stable-core-firing`: 29 of 29 entries; `decide_witnesses.log`).
 - **Survey.** On 120 random NINE states (powers of 2 in [2^-6, 2^6]) x 9 species, it gives:
 - 0 fires at 756 stable (state, species) pairs;
 - fire at every saddle pair with r0 > 0 (Cor. D1);
 - 0 fires at saddle pairs with r0 <= 0.

 The data is in `decide_NINE_31_6.json`.
 - **NINE_R survey.** 50 random states x 9 species give the same pattern: 0 fires at 270 stable pairs, fire at every
 saddle pair with r0 > 0, and 0 at saddle pairs with r0 <= 0 (`decide_NINE_R.log`).
 - **Checks.** Kill test KC1: `Phi = 1 + h_X zeta` holds exactly at all 14 study-Q witnesses.
4. **Which side of the fold the low-frequency Hopf branch is on (written proof, exact formula; KC2 numerical check 20/20).**
 - With `zeta = D/R`: `Re zeta(iw) = d6/b6 + (N2/b6^3) u + O(u^2)`, where
 `N2 = b6 b4 d6 - b6^2 d4 + b6 b5 d5 - d6 b5^2 = d6 (b6 a4* - b5 a5*)` and `a*` are the coefficients at the fold
 state `h_X = t_f`.
 - The firing threshold at frequency w (the infimum of the firing set, reached as `beta -> 0+`) [check `stable-core-firing`: not "the Hopf
 points of Q4's curve"] is `h_X = -1/Re zeta(iw) = t_f + (N2/(b6^3 zeta0^2)) u + O(u^2)`.
 - So when `b6 > 0, d6 < 0` (then `K1(0) = -d6 a5(t_f) > 0` automatically by Lemma A5; check `stable-core-firing` identity), the
 threshold branch enters the **stable** side (`a6 > 0`; Hurwitz where the fold is a saddle-node of a stable
 branch: NINE written proof, NINE_R quoted) iff `N2 < 0`.
 - Exact witnesses of that case: NINE E at `h_X/t_f = 0.9997`; NINE MpE at 0.9997 (`cex_lowspread_NINE_MpE.json`).
 - **Observed, not proved:** every one of the 29 exact stable-core witnesses (21 own + 8 check `decoy-criterion`; `classify.log`) and all 58 float stable-fire
 candidates have `N2 < 0`, including those with no fold. This suggests that `N2 < 0` (the real part of `zeta`
 initially decreasing) is necessary for stable-state firing.
5. **One-site cycle: never (exact, independently checked).**
 - For ONE and ONE_R, every species X and every positive state, an inert binder gives no imaginary pair.
 - Proof, for S0, S1, C1 and C2: `K1` has all coefficients negative (24 of 24 in ONE, 174 of 174 in ONE_R), so
 `Im zeta < 0`.
 - Proof, for E and F: `G1` has all coefficients positive (17 of 17 and 153 of 153), so `Re zeta > 0`.
 - This was checked by flint (`c_polys.py`) and independently by sympy from the reaction lists (`verify_one.py`).
6. **Low and high frequency (written proof).**
 - At high frequency `zeta ~ d1/(i w)` with `d1 > 0`, so there is never an imaginary pair at large `w`.
 - At low frequency, with `b6 < 0` (r0 < 0) there is never an imaginary pair [check `stable-core-firing` replacement proof; the original
 step invoked Theorem D, which needs `p0 r0 < 0`]: if `b6 < 0 < d6`, the fold `t_f = -b6/d6 > 0` is a positive
 state, so Lemma A5 gives `a5(t_f) > 0` and `K1(0) = -d6 a5(t_f) < 0`; if `d6 < 0`, then `zeta0 = d6/b6 > 0`.
 Uncovered edge cases: `b6 = 0`, and `b6 < 0` with `d6 = 0`.
 - For ME and MppF: `b6 > 0` implies `d6 > 0` (the 29-term identity), so `zeta0 > 0`; the same argument covers
 `b6 < 0` (edge case `b6 = 0` open). So for ME and MppF, and for every species when r0 < 0, a counterexample would have to be a mid-frequency
 excursion.
7. **Quantitative (upper bounds only).** Stable-state firing does not require extreme data. The table gives local
 optima of `max(conc. ratio, flux ratio)` (`c_spread.py`), each an exact witness:

 | net, X | conc. ratio | flux ratio | file |
 |---|---|---|---|
 | NINE, MpE | 29.5 | 29.5 | `cex_lowspread_NINE_MpE.json` |
 | NINE, E | 298 | 298 | `cex_lowspread_NINE_E.json` |
 | NINE, Mp | 908 | 908 | `cex_lowspread_NINE_Mp.json` |

 - The power-of-2 MpE witnesses also lie inside `[2^-6, 2^6]` for all concentrations and both cycle weights. This
 corrects check `decoy-criterion`'s sampling remark that none was found in `2^[-6,6]`.
 - No lower bound is proved. The binder still sequesters 96%-99.99% of X.

## Evidence for what may still be true (computed, sampling and adversarial search; no proofs)

| claim | evidence |
|---|---|
| (a) r0 = b6 < 0 implies never fires (every X, NINE and NINE_R) | 0 cases in all root-locus hunts (h_X eliminated): NINE 8000 states x 9 species (log range +-4), 16000 x {M, Mp, ME} (+-8), NINE_R 6000 x 9 (+-4), 8000 x 5 (+-8). One float hit was a cancellation artefact: exact r0 > 0. Nelder-Mead maximisation from Q2 starts stays at margin 0 (8 runs). Exact survey: 0 of the r0 <= 0 pairs. |
| (c) ME and MppF never fire | 0 in every hunt above. Maximum `arg zeta` over 18,000 states (log range +-10) is 0.498 pi < pi/2; the supremum is approached only at extreme ratios (2^+-13). Adversarial search stays at 0. |
| (b) M and Mpp never fire at a stable state | 0 stable-state cases in 20,000 + 12,000 extra wide (+-12) root-locus samples, 210 adversarial starts (NINE and NINE_R) and 168 stable pairs in the exact survey. For M with b6 > 0, d6 < 0, N2 >= 0 in 300,000 samples. Stable-state firing for Mp, E, F, MpE, MpF is rare: in the root-locus hunts 1-19 per 8,000 states, against 600-3,000 saddle-side Q2 states. |

Positive-coefficient (Positivstellensatz/LP) certificates for (a), (c) and the local version of (b) were searched up to
multiplier degree 3 (monomials) or degree 6 (in `u` and `c` only) and are **infeasible**. This is consistent with
the adversarial search: each margin's infimum is 0, reached only in limits, so a certificate of that kind cannot exist.
A proof will need structure. One reformulation (written proof, `c_me*.py` notes):
`zeta(l) = -(1/l)[M_XX + j_r (l - J_c)^(-1) m_c]`, so firing means the clamped network's loop gain enters the open
first quadrant. For ME, `m_c = v1 (e_Mp + e_E)` and `j_r = v0 (h_M e_M + h_E e_E)`.

## Kill tests (written before the runs)

| id | test | outcome |
|---|---|---|
| KC1 | `Phi(iw)` (study `decoy-criterion`, from the Jacobian) equals `1 + h_X zeta(iw)` (this study, symbolic), exactly | 14 / 14 |
| KC2 | `c2 = N2/b6^3` against a finite difference | 20 / 20 |
| KC3 | exact decision procedure fires at every exact witness | 28 / 28 |
| KC4 | Lean: forged flux, wrong `Lx`, swapped reaction columns, and study `decoy-criterion`'s MpE witness at a saddle are all refused by `coreOk`; flipping the last to `= true` fails | all refused; the flip fails as it should |
| KC5 | a witness with a zero rate constant is refused | the kernel refused one (a rounding bug, now fixed); the float-rounded NINE_R MpE witness was redone with all rates > 0 |
| KC6 | try to break (a), (b-M), (c) | not broken |

## Proposed CLAIMS.md rows (not applied)

| claim | status |
|---|---|
| D' (converse of the decoy corollary) | **W**: refuted |
| Stable-core decoy Hopf exists for X = Mp, E, F, MpE, MpF on NINE and NINE_R (21 own + 8 check `decoy-criterion` = 29 witnesses) | A (pair and core Hurwitz in Lean; Routh-Hurwitz meaning by hand) + B (sympy) |
| Root-locus elimination of h_X and the exact firing criterion `K1 > 0, R2 + h_X G1 < 0` | C (+ exact checks KC1, KC3) |
| Side formula `h_X(w) = t_f + N2 u/(b6^3 zeta0^2) + O(u^2)` | C (+ KC2) |
| ONE / ONE_R never fire, any X, any state | B |
| Low- and high-frequency exclusion for r0 < 0, and for ME / MppF | C |
| (a) r0 < 0 never fires; (c) ME, MppF never fire; (b) M, Mpp never at stable states; stable firing implies N2 < 0 | D (conjectures) |
| Stable firing with all concentration and flux ratios <= 29.5 (NINE, MpE) | A/B (exact witness) |

## Not done

- No proof of (a), (b) for M/Mpp, or (c). No lower bound on the ratios needed for stable-state firing.
- No first Lyapunov coefficients at the stable-core witnesses, so whether these Hopf points are super- or
 subcritical is unknown.
- Routh-Hurwitz, and the step from the integer identities to the eigenvalue statements, are not proved in Lean.
- No literature search.

## Files

- **Library:** `clib.py`, `c_polys.py` (symbolic R, D, G1, K1, N2), `berk.py`.
- **Searches:** `c_zeta.py`, `c_hunt*.py`, `c_adv.py`, `c_bt.py`, `c_nice.py`, `c_spread*.py`, `c_mirror.py`.
- **Exact checks:**
 - `c_exact.py` (study `decoy-criterion`'s `verify`);
 - `verify2.py` (sympy, independent);
 - `c_decide.py` (exact decision procedure);
 - `verify_one.py` (ONE / ONE_R);
 - `c_killtests.py`.
- **Lean:** `gen_lean_cex.py`, `CexWitness.lean` (31 theorems, 26 positive ones with no axioms), `CheckCheck.lean`,
 `lean_build.log`, `check_lean.log`.
- **Data:** `cex_*.json`, `check_converted.json`, `cand_*.json` (float candidates), `hunt_*.json`, `decide_*.json`,
 `classify.log`.
- **LP attempts:** `c_lp.py`, `c_try_*.py` (all infeasible).
- **CI:** `ci.sh`.
