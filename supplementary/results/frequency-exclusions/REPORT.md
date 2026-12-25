# study `frequency-exclusions` — the open exclusions for M/Mpp and ME/MppF (NINE, NINE_R)

**Independently checked in `frequency-exclusions`** (`checks/frequency-exclusions/NOTES.md`); check `frequency-exclusions`'s replacement
text R1–check `degree-witnesses-open-residual` applied below. status: A Lean kernel
(`decide +kernel`, no `native_decide`, no `sorry`; the Cauchy–Binet formula and the Kronecker-injectivity step are
argued by hand, as in study `sign-lemmas-and-witnesses`), B exact and checked by two implementations (flint and an independent sympy build from a
re-typed reaction list), C written proof, D computed/sampled. No literature search in this study.

Notation as in earlier studies Q/C and check `stable-core-firing`: convex coordinates `(h, c)`, `P = R + h_X D` (reduced core polynomial, degree
6), `R` = clamped (`h_X = 0`), `b_k, d_k` the coefficients of `R, D`, `a_k = b_k + h_X d_k`; at `l = i w`, `u = w^2`:
`G1 = Re(D conj R)`, `K1 = Im(D conj R)/w`, `zeta = D/R`. Firing criterion (check `stable-core-firing` C1, written proof): for `w > 0` with
`R(iw) != 0`, some inert binder gives `+-iw` iff `K1(u) > 0` and `R2(u) + h_X G1(u) < 0`.

## Bottom line

1. **Neither open exclusion is proved in full.** "M and Mpp never fire at a stable core state" and "ME and MppF never
 fire at any state" remain conjectures (computed). Every low- and high-frequency route is closed **pointwise**
 (check `frequency-exclusions` R1): at each fixed state there are `0 < w0 < w1` with no firing outside `[w0, w1]`. No bound on `w0`, `w1`
 that is uniform in the state is proved, so firing at arbitrarily small `w/b1` along a sequence of states is not
 excluded. check `stable-core-firing`'s two open edge cases are closed, and the remaining gap is reduced to explicit statements.
2. **New lemma (clamped fold lemma, kernel-checked for NINE, B for NINE_R).** For every species whose clamped determinant
 `b6 = a6|_{h_X=0}` can vanish, `b6 = 0` forces `b5 > 0`, by a closed-form certificate:

 | X | sigma | mu |
 |---|---|---|
 | M | `(hE + hME) v1` | 1 |
 | E | `(hM + hME) v1` | 1 |
 | ME | `(hM + hE)(hMpp + hF + hMppF) v1 v5` | `(hM + hE) v1 + (hMpp + hF + hMppF) v5` |
 | Mpp, F, MppF | mirror images | |

 with `v1 = c1 (+ c3)` and `v5 = c2 (+ c5)` the fluxes of `M + E -> ME` and `Mpp + F -> MppF` (NINE_R terms in
 brackets), and `sigma b5 - mu b6 = P` having no negative coefficient (`P != 0`). Same shape as study `sign-lemmas-and-witnesses`'s Lemma A5.
 `b5` of Mp has only positive coefficients; for MpE, MpF the case `b6 = 0` cannot occur (`b6 > 0`).
3. **Theorem P1 (every species, any positive state with `a6 > 0`; written proof on kernel-checked/B lemmas).** At any positive
 state of NINE or NINE_R with `a6 > 0` (Hurwitz stability is not needed; check `frequency-exclusions` check `elliptic-family`), an inert binder on any species
 cannot produce an imaginary pair `+-iw` with `w` small or large: there are `0 < w0 < w1` (depending on the state)
 with no firing for `w in (0, w0] u [w1, inf)`. Decoy Hopf points at stable states occur at `w` in
 `(w0(state), w1(state))` (check `frequency-exclusions` R1); this is a pointwise statement, not a uniform one.
4. **Theorem P2 (ME, MppF, every state; closes check `stable-core-firing`'s edge cases).** The same conclusion holds for X = ME, MppF at
 **every** positive state, stable or not, including `b6 = 0` and `b6 < 0 = d6` (check `stable-core-firing` C5's open edges).
5. **Lemmas for the line picture of M, Mpp.** Limit fold lemma `d6 = 0 => d5 > 0` (kernel-checked for NINE, B for NINE_R;
 `sigma = (hMpp + hF + hMppF) v5`, `mu = 1`) and edge lemma `d6 = 0 => Lam := b5 d5 - b6 d4 > 0` (NINE, exact, independently checked:
 flint + sympy; 12-term sigma, 457-term free multiplier, 3,906-term P; check `frequency-exclusions` also checked Mpp directly; the Lean run
 of this identity was killed for memory on the 8 GB machine). Together they exclude low-frequency firing, uniformly
 along the line, on the edge lines `d6 = 0 < b6` (where `zeta(0) = 0`; stability of every state on these lines is
 computed, check `frequency-exclusions` R3: 397 lines, no exception).
6. **Mirror symmetry (exact, independently checked, exact; check `frequency-exclusions` confirmed it for all 9 species):** the relabelling M<->Mpp, E<->F, ME<->MppF, MpE<->MpF (with c1<->c2; NINE_R also
 c3<->c5, c4<->c6) maps each network and every `a_k` onto itself, and `b_k, d_k` of X onto those of mirror(X). Every
 statement for M (ME) transfers to Mpp (MppF).
7. **What is still open, precisely** (section "Reduction"): for ME, that `zeta` never touches the positive imaginary
 axis (I) and never crosses the negative real axis (II) at `u > 0`; for M, that no fold state of a `b6 > 0 > d6` line
 fires and that `zeta` avoids Q2 on lines with `d6 >= 0`. Low-frequency piece N2 (check `stable-core-firing`'s target): see item 10.
8. **The axis statements (I), (II) for ME were not certified.** LP margins for positive-coefficient certificates
 with a free multiplier: (I) −0.17, −0.024, −0.0041, −0.00068 at multiplier weights 1–4; (II) −0.144, −0.025,
 −0.0049 at weights 1–3. They shrink about 6x per degree, consistent with a margin that tends to zero on a boundary
 face of the compactified parameter space (numerically: at the extremes of the log range), where such certificates
 need unbounded degree.
9. **No counterexample (computed).** (check `frequency-exclusions` check `degree-witnesses-open-residual`: for ME, `b6 = d6 = 0` is impossible in the open orthant by the ME
 identity, so the only corner for ME is at the orthant boundary.) Polynomial-form margin hunts (log range up to ±10, Nelder–Mead from the 20 best,
 NINE and NINE_R) find no firing for ME at any state or for M at stable states; the same code on X = MpE (control)
 finds stable firing at once (margin 0.707). The clamped and limit polynomials `R`, `D` of M and ME showed no complex
 root in the open right half-plane in 20,000 states each — a necessary condition for (c) (argument below).
10. **N2 (b6 > 0 > d6 => N2 > 0 for M; check `stable-core-firing`'s suggested target) is not certified.** At a fold state it is
 `G := a5^2 + h_X (a4 d6 - a5 d5) > 0` on `{a6 = 0}`. LP margins (bihomogeneous multipliers, free multiplier of
 `a6`; a certificate needs margin >= 0):

 | multiplier bidegree | (1,1) | (2,1) | (1,2) | (2,2) | (3,2) | (3,3) | (4,2) |
 |---|---|---|---|---|---|---|---|
 | margin | −0.034 | −0.0024 | −0.017 | −0.00093 | −4.3e-5 (IPM) | −1.7e-5 (IPM) | time limit (3000 s) |

 In the h_X-free form `s0 N2 = P + s1 b6 + s2 (−d6) + s3 b6 (−d6)` the margins were −0.61 (0,0), −0.018 (1,1), and
 (2,2) hit the time limit. Numerically `N2 > 0` on `b6 > 0 > d6` with normalised margin ≥ 0.32 (NINE, log range 9,
 200,000 states) and ≥ 0.43 (NINE_R). Probable reason the margins creep towards 0: `N2` vanishes on the corner
 `b6 = d6 = 0` of the region (all four terms carry `b6` or `d6`), where it is only linear,
 `N2 ≈ b5 (b6 d5 − d6 b5)`; there the quadratic terms `−b6 (−d6) b4 − b6^2 d4` must be paid for, which positive-
 coefficient certificates do only at growing degree. On the two edges `N2` is positive by proof: `N2 = −d6 b5^2`
 on `b6 = 0`, and `N2 = b6 Lam > 0` on `d6 = 0` (edge lemma).

## Theorem P1 and its proof

**Statement.** NET in {NINE, NINE_R}, any species X, any positive state with `P` Hurwitz. Then for some
`0 < w0 < w1`, no inert binder (`alpha, beta > 0`) gives an eigenvalue pair `+-iw` with `w <= w0` or `w >= w1`.

**Proof.** `Im(P conj R) = h_X w K1` and `Re(P conj R) = R2 + h_X G1`; firing at `w` needs `K1 > 0` and
`Re(P conj R) < 0` (or `R(iw) = 0`, handled below).
- *High frequency.* `K1(u) = -d1 u^5 + O(u^4)` with `d1 = d a1/d h_X > 0` (the total flux of the reactions consuming
 X). So `K1 < 0` for large `u`.
- *Low frequency.* At `u = 0`: `Re(P conj R) = b6 (b6 + h_X d6) = b6 a6` and `K1(0) = d5 b6 - d6 b5`. Stability
 gives `a6 > 0`.
 - `b6 > 0`: `Re(P conj R)(0) > 0`.
 - `b6 < 0`: then `d6 > 0` and `t_f := -b6/d6 in (0, h_X)`. The point with `h_X` replaced by `t_f` is a positive
 state with `a6 = 0`, and `K1(0) = -d6 (b5 + t_f d5) = -d6 a5(t_f) < 0` by Lemma A5 (NINE kernel-checked, study `sign-lemmas-and-witnesses`; NINE_R
 exact, independently checked, check `sign-lemmas-and-witnesses`).
 - `b6 = 0`: then `d6 > 0`, `b5 > 0` (clamped fold lemma; Mp: `b5 > 0` coefficientwise), `K1(0) = -d6 b5 < 0`, and
 `R(iw) = i w b5 + O(w^2) != 0` for small `w > 0`.
 By continuity in `u` the strict signs persist on `(0, w0^2]`. QED.

## Theorem P2 (ME, MppF at every state)

**Statement.** NET in {NINE, NINE_R}, X in {ME, MppF}, any positive state. For some `0 < w0 < w1`, `zeta(iw)` is not
in the closed second quadrant for `w in (0, w0] u [w1, inf)`; hence no binder fires there, at any `h_X`.

**Proof** (study `stable-core-firing` item 6, check `stable-core-firing` C5, plus the two edges). High frequency as above. At `u = 0`, `G1(0) = b6 d6`,
`K1(0) = d5 b6 - d6 b5`. Identity (study `sign-lemmas-and-witnesses`, kernel-checked NINE; NINE_R 464 terms, `checks/decoy-criterion/check` `sign-lemmas-and-witnesses`):
`(hM + hE) d6 - b6 = P_ME` with no negative coefficient, `P_ME != 0`.
- `b6 > 0`: the identity gives `d6 > 0`, so `G1(0) > 0`.
- `b6 < 0 < d6`: `K1(0) = -d6 a5(t_f) < 0` (Lemma A5 at the positive fold state).
- `b6 < 0, d6 < 0`: `G1(0) > 0`.
- `b6 < 0 = d6` (check **`stable-core-firing` edge**): `K1(0) = d5 b6 < 0`, because `d5` of ME has only positive coefficients (NINE 53 terms,
 Lean `d5ME_pos_NINE`; NINE_R 760 terms, exact, independently checked).
- `b6 = 0` (check **`stable-core-firing` edge**): the identity gives `d6 = P_ME/(hM + hE) > 0`; the clamped fold lemma gives `b5 > 0`; so
 `K1(0) = -d6 b5 < 0` and `R(iw) != 0` for small `w > 0`.
MppF by the mirror. QED.

## Reduction of the remaining gap

**Line picture (check `stable-core-firing` C1).** On a line (all but `h_X` fixed) the firing set is an open ray `(thr, inf)` or empty.
- **X = ME, MppF** (any state): firing anywhere on the line iff `zeta(iw)` is in the open Q2 for some `w > 0`.
 By Theorem P2 the curve `w -> zeta(iw)` starts and ends outside the closed Q2; to enter Q2 it must meet the boundary.
 Sufficient for the conjecture (written proof): **(I)** `G1 = 0, u > 0 => K1 < 0` and **(II)** `K1 = 0, u > 0 => G1 > 0`.
 (They are sufficient, not shown to be necessary: a curve could touch the boundary of Q2 without entering it.)
- **X = M, Mpp** (stable states): on lines with `d6 > 0` the stable states are unbounded above **if `D_X` is
 Hurwitz** (computed; check `frequency-exclusions`: no exception in 1597 states), and on edge lines `d6 = 0 < b6` stability of every state is
 computed (check `frequency-exclusions`: 397 lines, no exception) (check `frequency-exclusions` R3); there the requirement is `zeta` never in Q2; on lines with `b6 > 0 > d6` the stable states are `h_X < t_f` and the
 requirement is that the **fold state** `h_X = t_f` does not fire (`Pt/R` not in open Q1, `P = l Pt` at the fold).

**Necessary condition (written proof).** If `R(iw0) = 0` for some parameter and `w0 > 0`, with the crossing transversal, then
for nearby parameters a perturbation that moves the root across the axis in both directions produces circles in two
opposite open half-planes of directions, and one of any two opposite open half-planes meets the open Q2 (check `frequency-exclusions` R4;
the claim needs the perturbation not to be tangent to the curve, so it stays written proof); so (c) for ME forces `R_ME` and `D_ME` to have no imaginary roots. The
sample (`rhopf.py`, 20,000 states, log range ±6) found no complex root in the open right half-plane for `R` or `D` of
M or ME (computed), consistent with both conjectures.

**Status of (I) and (II).** Numerically both hold: at the positive roots of `G1` the normalised `K1` is at most
−0.0071, and at the positive roots of `K1` the normalised `G1` is at least 0.064 (`axisnum.py`, 20,000 states, log
range ±6). At positive points they are strict at `u -> 0` as well: `G1(0) = b6 d6 = 0` forces `b6 = 0 < d6` or
`d6 = 0 > b6` (the ME identity), and then `K1(0) = -d6 b5 < 0` or `d5 b6 < 0`; and `K1(0) = 0` with `G1(0) <= 0` is
impossible by the case list of Theorem P2. (I) alone would also give that `R_ME` and `D_ME` have no imaginary roots
(there `K1 = G1 = 0`). The LP margins above did not reach 0.

## Kill tests and counterexample hunts

| id | test | outcome |
|---|---|---|
| KP1 | every LP certificate re-checked exactly (flint) and independently (sympy, re-typed reactions) | all pass |
| KP2 | Lean: 10 forged inputs (clamped: wrong species, swapped multiplier, zero sigma, mu x3, ME mu without f, target := b6, `d5` of M all-positive; limit: Mpp sigma for M, no sigma, clamped polynomials in place of limit ones) | all refused; a forgery flipped to `= true` is rejected |
| KP3 | mirror relabelling is an automorphism and maps b, d of X to those of mirror(X) | exact, NINE and NINE_R |
| KP4 | hunts for ME (any state) and M (stable), NINE, NINE_R, log range 6 and 10 | no candidate. "Sup margin 0" is attained trivially at `u -> 0` (`zeta(0)` on the boundary of Q2 when `b6 < 0 < d6`; threshold `-> t_f` on type-B lines); it is not an indicator of a near-counterexample (check `frequency-exclusions` check `exact-steady-state-counts`). check `frequency-exclusions`'s own 12 hunts with normalised margins: no firing; 6 float optima re-decided exactly, none fires |
| KP5 | same hunt on MpE (control) | stable firing found at once (0.707) |
| KP6 | R, D of M and ME: complex roots in the open RHP | none in 20,000 states each |

## Files

- `plib.py` (setup), `margins.py`, `margins2.py`, `foldnum.py`, `gnum.py`, `n2sign.py`, `split.py`, `lam.py`,
 `gmin.py`, `rhopf.py`, `axisnum.py`, `hunt.py` (numerics, computed); `hunt_*.json`, `hunt.log`.
- LP: `lp2.py`, `lp_fold.py`, `lp_n2.py` (first attempts, too large), `lp_eq.py` (bihomogeneous, equality multiplier),
 `lp_axis.py` (axis statements). Certificates: `cert_*.json`; `certify.py`, `check_certs.py` (flint),
 `verify_sympy.py`, `verify_clamp_sympy.py` (independent sympy), `clamp_certs.py` (closed forms), `mirror.py`.
- Lean (`lean/`, Lean 4.24 core; check `frequency-exclusions` R2: statements are dehomogenised, `c1 = 1`, `c2 = f`; since `a_k` is
 homogeneous of degree k in c, this is equivalent to the homogeneous certificates in `clamp_certs.py`; the link
 from `coeffF` to the characteristic polynomial (Cauchy–Binet) and from a nonempty nonnegative merged list to
 positivity on the orthant is argued by hand): `S11Clamp.lean` (6 clamped fold lemmas, `b5` of Mp positive, `d5` of ME and MppF
 positive), `S11Limit.lean` (limit fold lemma for M, Mpp), `S11Forge.lean` and `S11ForgeLimit.lean` (10 forged inputs,
 all refused), `S11Flip.lean` (flip rejected), `S11Audit.lean`, `build.sh` (sequential, peak 3.7 GB, ~2.5 min);
 study `sign-lemmas-and-witnesses` modules copied unchanged (`SignLib`, `Nets`, `NineLits`, `NineA5`, `NineA6`). 11 theorems of this study plus
 study `sign-lemmas-and-witnesses`'s `a5NINE_eq`, `a6NINE_eq`; every one depends on `propext` only. `gen_lean_edge.py` (edge lemma in Lean) is
 kept but its output was not built (memory).
- CI: `ci.sh` (exact checks, ~20 s), `ci.sh --lean` (adds the Lean build).

## CLAIMS.md rows

See `CLAIMS.md` rows 109 onward, which use check `frequency-exclusions`'s status.
