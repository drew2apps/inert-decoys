> The written proofs in these notes (the uniform fast-binder bound; the Hurwitz step for the reversible cycle) are given in full, in final form, in the appendix of the paper (`paper/main.pdf`). These notes are the working record of the independent check.

# check `decoy-criterion` — independent check of study `decoy-criterion` (inert binder / "decoy Nyquist"), rounds 1 and 2


Target: `.` branch ``, commits d6f9cde and 0bb20ec, folder
`results/decoy-criterion/`. Study files were only read. check `decoy-criterion` code does not import `qlib.py`; it re-types
the reactions (`checklib.py`), rebuilds Jacobians, computes characteristic polynomials with its own Berkowitz code
(checked against flint), and decides stability with its own Routh array (checked against numpy). The `.pkl`
certificates were not loaded; check `decoy-criterion` rebuilt every polynomial identity itself.

## Headline

1. **Conjecture D' (the converse) is false.** At *stable* core steady states of NINE and of NINE_R, one inert
 binder on MpE or on MpF can give an exact imaginary pair. The other roots are stable (exact Routh), and the
 transversality number is nonzero. That makes 8 exact counterexamples, 2 of them kernel-checked in Lean. The
 claims "the decoy oscillator lives only on the unstable middle state" (REPORT item 7, round 1) and "exactly on
 the middle branch of the switch" (THEOREM.md) are **withdrawn**.
2. Q1, Q2, Q4, Theorem D and Corollary D1 **hold**: check `decoy-criterion` recomputed each exactly and independently. Lemma A5 is
 upgraded to exact, independently checked: the check `decoy-criterion` polynomials in convex coordinates reproduce the G1 identity term for term (474 /
 15,504 terms, none negative). The ME/MppF identity **also holds for NINE_R** (464 terms, none negative), which
 the study had not shown.
3. The "13 + 13 misses" do not exist. With an exact decision procedure there are 0 misses in 12,760 (saddle,
 r0 > 0) pairs. The study's round-2 sampling driver is not in the tree, so its table cannot be reproduced.
4. "Other five roots stable at every double-zero point" is **false** as a general statement: 8 exact exceptions,
 each with a positive real root.
5. Q3's uniformity gap can be closed pointwise; a proof is given below.
6. Prior art: the dynamics are **not new**. A dual futile cycle with one slow, linear, reversible enzyme
 inactivation oscillates (Suwanmajo & Krishnan 2018; Marrone, Sepulchre & Ventura 2023). After Z is eliminated,
 that model has exactly the Q1 Jacobian with X = E or F. The exact quadrant criterion and Theorem D were not found
 in the sources read.

## Claims, restated with every hypothesis, and verdicts

### Q1 — HOLDS (exact, independently checked)
*Statement.* N is any mass-action network, x a positive steady state with Jacobian J, and X a species. Add a new
species Z, a new species XZ and the reactions X + Z ⇌ XZ (rates kon, koff) at the binding equilibrium
kon x_X z = koff xz. Then det(l − J_ext) = l·[(l+β)p(l) + α l r_X(l)], with p = det(l − J), r_X = det(l − J^X)
(row and column X deleted), α = kon z and β = kon x_X + koff. Also p = l r_X − h_X D_X with D_X free of h_X, so
r_X = p|_{h_X=0}/l.
*Checks.* The identity holds for a generic symbolic matrix J (n = 2, 3, 4; `t_q1.py`), so it uses no structure of
J, no conservation law and no count of the laws that contain X. It also holds exactly when built from the reactions:
108 cases, all 9 species, NINE and NINE_R, including MpE, MpF, ME and MppF, which each lie in two conservation laws.
Clamping (column X set to 0) gives l·r_X exactly in all 108 cases.
*Bookkeeping.* If c conservation laws exist and at least one has w_X ≠ 0, then p = l^c p_red and
r_X = l^{c−1} r_red. The laws with w_X = 0 restrict to left null vectors of J^X, so this holds however many laws
contain X. In all 108 cases r_red(0) ≠ 0. If X lies in **no** conservation law, r_X carries l^c and Phi has a pole
at 0, so Q4 and Theorem D do not apply. Theorem D states this hypothesis; the REPORT's Q4 should state it too.
Realisability (kon < β/x_X, koff = β − kon x_X, z = α/kon) is correct. The core rate constants are unchanged; the
total of X (now including XZ) changes.
*Replacement text:* none needed. Add to Q4: "X must lie in the support of at least one conservation law".

### Q2 — HOLDS WITH GAPS (written proof, reviewed)
*Missing hypotheses:* ω > 0 and r_X(iω) ≠ 0. If p(iω) = r_X(iω) = 0, every binder gives ±iω, yet Phi is undefined.
*Replacement text:* "Let ω > 0 with r_red(iω) ≠ 0. Then ±iω are eigenvalues of the extended Jacobian for some
α, β > 0 iff Phi(iω) = p_red(iω)/r_red(iω) lies in the open second quadrant. The pair (α, β) is then unique and
given by β = ω(−Re Phi)/Im Phi, α = Im Phi·(β² + ω²)/ω. This gives an eigenvalue pair; it does not by itself give a
Hopf bifurcation." With the reduced form p_red/r_red the formula avoids dividing by l. The map
(α, β) ↦ −α/(iω+β) onto the open second quadrant was checked by hand and is a bijection.

### Q3 — HOLDS (limit statement); uniformity gap CLOSED pointwise (written proof, independent check proof, unreviewed)
The algebraic identity p + κ l r = (1+κ)·p[h_X → h_X/(1+κ)] is correct, because p is affine in h_X. The point is a
positive steady state of the core with the same fluxes and other rate constants.
*Replacement proof of uniformity.* Fix a core state and κ > 0 with p0 + κ r0 ≠ 0, i.e. the state at x_X(1+κ) is
not a fold. Set G_β = (l+β)p_red + κβ r_red, so G_β/β = (l/β)p_red + p̃ with p̃ = p_red + κ r_red.
(i) p_red and r_red are monic of the same degree m. So for |ω| ≥ R, with R independent of β,
Re[(iω/β + 1) + κ r_red/p_red](iω) = 1 + κ Re(r_red/p_red) ≥ (1+κ)/2 > 0, and G_β(iω) ≠ 0.
(ii) On [−R, R], G_β/β → p̃ uniformly. If the core has no nonzero imaginary eigenvalue at any positive steady
state, then p̃ has no root on i[−R, R]; 0 is covered by p0 + κ r0 ≠ 0. So min|p̃| > 0 there.
Hence there is β̄ such that β ≥ β̄ gives no imaginary root. The bound is not uniform as κ → κ* = −p0/r0, where the
Q4 double zero sits at finite β0. *Replacement sentence:* "For every core state and every κ ≠ −p0/r0 there is β̄
with no imaginary eigenvalue for β ≥ β̄ (α = κβ)." status note: "Hopf-free" is written proof for NINE (CLAIMS.md 51) and only
quoted for NINE_R (Vassena, quoted).

### Q4 and Theorem D — HOLD (exact, independently checked for the algebra, C for the argument)
*Hypotheses:* X lies in the support of a conservation law; p0 r0 < 0; W = p1 r0 − p0 r1 > 0. Then
α0 = p0²/W and β0 = −p0 r0/W give a double zero, and for each small ω > 0 there is an exact pair ±iω.
*Theorem D:* s* = r0/(r0 − p0), and the fold state x_X/s* satisfies W = (r0 − p0)p1*.
*Checks.* The symbolic identity holds (`t_D.py`). On every one of 802 exact fold-state checks (NINE and NINE_R,
random saddles and stable states with p0 r0 < 0): exact steady state with positive rate constants, a6* = 0,
W = (r0 − p0)p1*, and p1* > 0. Double-zero data from `t_dich.py`: W > 0 at all 12,760 (saddle, r0 > 0) pairs,
the zero is exactly double (the l² coefficient is nonzero), and the formula values for α0 and β0 are confirmed.
*Error in the "reading" paragraph.* The final-value theorem is invoked at a saddle, where nothing relaxes. The
formula is also misprinted: it should be e^T(l − J)^{-1}e = r/p, not l·e^T(...). check `decoy-criterion` verified exactly
(3,258 cases) that dx_X/dε = r0/p0 along the steady-state branch when species X is injected. *Replacement text:*
"p0 r0 < 0 iff, along the branch of steady states obtained by injecting species X (which raises every conserved
total that contains X), the free concentration x_X decreases (implicit-function derivative dx_X/dε = r0/p0)."
*Stability of the other roots is false in general.* Of the double-zero points, 5 of 3,308 (NINE, span 9) and 3 of
3,261 (NINE_R, span 9) have a positive real root among the other five. Example: NINE, X = E, root ≈ +4.98e-4
(`dich_*_2_9.json`, key `dz_unstable`). The study's "at all 6,324 double-zero points…" is sample-specific and must
not be read as a pattern.

### Corollary `galois-groups` — HOLDS (exact, independently checked + C)
*Lemma A5* (proof in `studies/dual-futile-cycle-hopf-search/ROUND2.md` §Lemma A5, certificate `r2_verify.py` /
`r2_cert_a5_exact.pkl`; CLAIMS.md 51 notes that it is immediate from Vassena Prop. 4.2). check `decoy-criterion` recomputed it
independently. In convex coordinates with its own a5 and a6 (principal minors of N diag(v) Yᵀ), it found
C11·C33·a5 − a6(C11 + C33) has **474 terms (NINE) and 15,504 terms (NINE_R), 0 negative**, with
C11 = v(M+E→ME)(hM+hE) + (v(ME→Mp+E) + v(ME→M+E))hME and C33 the mirror for MppF. **exact, independently checked.**
*MpE / MpF:* a6|_{h_X=0} has 8 terms in NINE and 128 in NINE_R, all positive. NINE_R's a6 has 112 negative
monomials, all containing both hMpE and hMpF. Both reproduced.
*ME / MppF:* (hM+hE)∂a6/∂hME − a6|_{hME=0} has 29 terms (NINE) and **464 terms (NINE_R)**, 0 negative, and the
MppF mirror is the same. The NINE_R case is new.
*Replacement:* in "The ME/MppF statement was certified for NINE only", change "NINE only" to "NINE and NINE_R (check `decoy-criterion`)".

### Conjecture D' (converse) — FAILS (W)
Exact decision: Phi in the open second quadrant for some ω > 0 is decided by real-root isolation (flint, with
certified balls) of Re and Im of p_red(iω)·conj(r_red(iω)), then exact sign tests between the roots.

| sample (3000 states, x and fluxes 2^U[−s,s]) | saddle and r0 > 0: fires | all other pairs: fires |
|---|---|---|
| NINE, s = 6 | 3153 / 3153 | 0 / 23,847 |
| NINE_R, s = 6 | 3038 / 3038 | 0 / 23,962 |
| NINE, s = 9 | 3308 / 3308 | **5 / 23,692** (stable core: MpE 2, MpF 3) |
| NINE_R, s = 9 | 3261 / 3261 | **3 / 23,739** (stable core: MpE 1, MpF 2) |

Each of the 8 hits was rebuilt as a clean witness (ω ∈ {1, 1/2, 1/32, 1/128, 1/512, 1/1024}) and checked from
the reactions (`converse_counterexamples.json`, `t_cex_verify.py`):
- exact positive steady state;
- core reduced polynomial Hurwitz-stable (a6 > 0);
- (l² + ω²) divides chi_ext;
- the remaining 5 nonzero roots are exact-Routh stable;
- Re dλ/dα ≠ 0.

These are therefore Hopf points of NINE + binder at stable core states, up to the first Lyapunov coefficient,
which was not computed. Two are kernel-checked in Lean (`lean/CheckConverse.lean`, no axioms) for the steady state and
the pair. They are rare and extreme: rate constants span about 2^−11 to 2^21, and Z binds about 99.97 % of MpE.
*Replacement for D':* "For NINE and NINE_R: at every saddle and for every X with a6|_{h_X=0} > 0, some inert binder
gives an imaginary pair (Corollary D1, proved). At stable core states this also happens, rarely, for X = MpE and
MpF (exact counterexamples). It was never observed for X = ME or MppF or at r0 ≤ 0 saddles (sampling, computed)."
Remove "exactly on the middle branch" and "exactly for those species…" from THEOREM.md and REPORT.md.
Round-1 REPORT item 7 ("At a stable core state no inert binder … gave an imaginary pair"; "never fires at stable
states") is also withdrawn.

### The 13 + 13 misses — explained (D)
There are none under exact decision: 12,760 of 12,760 (saddle, r0 > 0) pairs fire. The study's driver for the
round-2 table, the 3299 / 3025 counts and `double_zero_example.json` is **not committed**, so those numbers
cannot be reproduced. Replace them with the check `decoy-criterion` table above.

### Lean `HopfWitness.lean` — HOLDS as stated (A), with scope caveats
The file was rebuilt with lean-4.24.0: 14 `_ok` and 4 `_forged_refused` theorems; `#print axioms` shows none.
*What is proved:* for the integer data (N, Yt, FL, XA, …), `check = true`. Mathematically that is: positive
fluxes with N·fl = 0, positive x, and J(u + iv) = iω(u + iv) with u ≠ 0, where J = N diag(fl) Ytᵀ diag(1/x).
*What is not proved in Lean:*
- that N and Yt are NINE (or NINE_R) plus the binder (only the docstring says so);
- the step from the identities to "eigenvalue" (stated as not proved);
- stability of the other roots, transversality, Lyapunov coefficient;
- that this is the network's Hopf point rather than an imaginary pair.

check `decoy-criterion` checked in Python that the N and Yt literals of all 14 certificates equal check `decoy-criterion`'s reaction build (14/14). In
`CheckConverse.lean` it adds `_net` theorems pinning N and Yt to literals, plus 6 new forgeries, all refused: swap
u/v, negate ω, double the binder fluxes, empty lists, drop the XZ coordinate, double ω. Nothing is vacuous:
u ≠ 0, ω > 0 and all lengths are checked. Note: all 14 study witnesses are at saddle cores (a6 < 0).

### Explicit example (`double_zero_example.json`) — HOLDS (B)
Recomputed from the reactions with check `decoy-criterion` code: exact steady state; zero multiplicity 6; the other five roots are
exact-Routh stable; p0 = −19, r0 = 19/2, W = 13357/2, α0 = 2/37, β0 = 1/37 equal kon·z and kon·x + koff.
The core is a saddle.

## Prior art (searched; WebSearch, about 8 queries; abstracts and snippets read, no full texts)
- **Suwanmajo & Krishnan, J R Soc Interface 15:20180109 (2018).** A minimal oscillator: double phosphorylation
 plus linear enzyme activation/inactivation, as described by Marrone, Sepulchre & Ventura, Sci Rep 13 (2023),
 doi:10.1038/s41598-022-27047-4. Without the inactive-enzyme variables, the model is the double phosphorylation
 cycle, which cannot oscillate. After Z is eliminated, its Jacobian is exactly Q1's with X = E or F
 (the independent check's derivation gives chi = (l+b)p + a l r, without the extra l). **So "one slow reversible exchange of
 an enzyme makes the dual futile cycle oscillate" is prior art.** Q1/Q2 as an exact criterion, Theorem D, the
 MpE/MpF "every saddle" result and exact rational Hopf points were not found in the sources read.
- **Jayanthi & Del Vecchio, PLoS ONE 7:e41019 (2012)** and the 2010 conference version: adding DNA binding sites
 (decoys) tunes or creates oscillations in an activator–repressor clock, analysed by root locus. This is close in
 spirit to Q2 (a frequency-domain locus over the binder parameters), but for gene circuits.
- **Retroactivity and load:** Del Vecchio, Ninfa & Sontag, MSB 2008 (cited from memory, not re-read); Ventura et al., PNAS 107:10032 (2010)
 (downstream target alters a covalent modification cycle); Jiang et al., Sci Signal 4:ra67 (2011);
 Ventura, Sepulchre & Merajver, PLoS Comput Biol 2008 ("hidden feedback"); Sepulchre & Ventura, Acta Biotheor
 2013 (intrinsic feedbacks give bistability and oscillations in MAPK cascades). Qualitative precedent.
- **Sequestration oscillators:** Kim & Forger, Mol Syst Biol 2012, doi:10.1038/msb.2012.62. Buchler and Louis was not read.
- **Inheritance:** Banaji, SIADS 2020, arXiv 1906.09070. Adding reversible reactions with new species (it names
 sequestration X + Z ⇌ XZ) *preserves* nondegenerate oscillation. This is the opposite direction, but it means the
 8 check `decoy-criterion` witnesses and the 14 study witnesses carry over to larger networks. See also Banaji 2018 (arXiv 1706.00684)
 and Banaji, Boros & Hofbauer (arXiv 2112.06801).
- **Hell & Rendall** (arXiv 1509.02667): Hopf in the MAPK cascade. They note Bogdanov–Takens algebraic conditions
 (BT.0) at a point of the truncated cascade. The double zero there arises in the cascade, not from a binder.
- **Conradi, Mincheva & Shiu** (arXiv 1809.02886) on Hopf in the mixed-mechanism futile cycle; Obatake et al.
 (arXiv 1903.02617). Relevant context.
- **Feliu & Wiuf, J R Soc Interface 2013 (intermediates):** XZ with a *new* Z is not an intermediate in their sense.
 Not directly applicable.
- Matrix determinant lemma, Schur complement, Nyquist or small-gain treatment of an added binder in CRN theory: not
 found in sources read. Buffering structures (Okada–Mochizuki) concern a different factorisation.

## Proposed CLAIMS.md rows

| claim | status | evidence |
|---|---|---|
| Q1 identity chi_ext = l[(l+β)p + α l r_X], any J; r_X = p\|_{h_X=0}/l | B | generic symbolic n ≤ 4 + 108 exact from reactions (check `decoy-criterion`) + study |
| Q2 quadrant criterion (ω > 0, r_red(iω) ≠ 0), rational α, β | C | reviewed (check `decoy-criterion`) |
| Q3 fast-binder limit; no pair for β ≥ β̄(state, κ), κ ≠ −p0/r0 | C | check `decoy-criterion` proof (unreviewed); Hopf-free input: NINE C, NINE_R E |
| Q4 + Theorem D (fold state, W = (r0 − p0)p1*) | B (algebra) + C | symbolic; 802 exact fold checks (check `decoy-criterion`) |
| Lemma A5 (a6 ≥ 0 ⇒ a5 > 0), NINE and NINE_R | B | G1 certificate + check `decoy-criterion` independent recomputation (474 / 15,504 terms) |
| Corollary D1 (every saddle, X with r0 > 0; MpE, MpF always) | B + C | sign patterns reproduced (check `decoy-criterion`) |
| ME/MppF: r0 ≤ 0 at every saddle, **NINE and NINE_R** | B | 29 / 464 terms, 0 negative (check `decoy-criterion`) |
| 14 study witnesses: steady state + pair | A | Lean rebuilt; N/Yt checked against reactions |
| 14 study witnesses: other roots stable | B | check `decoy-criterion` re-verification (exact Routh) |
| **D' converse** | **W** | 8 exact counterexamples at stable cores (MpE, MpF), 2 in Lean |
| "decoy oscillator only on middle branch", "never fires at stable states" | **W** | same |
| double-zero points: other roots stable | **W** as a general claim | 8 exact exceptions; D for "usually" |
| check `decoy-criterion` counterexamples: steady state + pair | A | `lean/CheckConverse.lean` |
| check `decoy-criterion` counterexamples: core stable, other roots stable, transversal | B (exact, one implementation) + D | `t_cex_verify.py` |
| "13 + 13 misses" table | W (unreproducible; driver not committed) | replaced by check `decoy-criterion` exact table (D) |
| dynamics "slow enzyme exchange makes the dual futile cycle oscillate" | E (prior art) | Suwanmajo & Krishnan 2018 |

## Next steps (suggested)
1. Apply the withdrawals and replacement texts above. Commit the round-2 driver, or drop its table.
2. New target theorem, supported by all evidence so far: for X = ME or MppF, Phi never enters the second quadrant
 at any state. Also characterise exactly when stable-state firing for MpE/MpF happens (a semialgebraic condition
 in one variable ω; try a positivity certificate on the complement).
3. Compute the first Lyapunov coefficient at the 8 check `decoy-criterion` points and at the 14 study points. Do a BT normal form at
 double-zero points; the 8 unstable-remainder points show that BT on a stable branch is not automatic.
4. Lean: the A5 identity (474 terms) and the ME/MppF identities are small enough for kernel certificates.
5. Position the paper against Suwanmajo & Krishnan 2018 / Marrone et al. 2023 (same dynamics) and
 Jayanthi & Del Vecchio 2012 (root locus of decoys). The novelty is the exact criterion and Theorem D.

## Files (all under checks/decoy-criterion/)
- `checklib.py`: library.
- `t_q1.py`: Q1.
- `t_poly.py`: a5, a6, A5, sign patterns, ME/MppF.
- `t_D.py`: Theorem D, fold states, the "reading" derivative, double-zero instability.
- `t_dich.py`: exact dichotomy.
- `t_cex.py`, `t_cex_verify.py`: counterexamples.
- `t_crosscheck.py`: study witnesses, Lean literals, example.
- `t_lean_gen.py`: generates `lean/CheckConverse.lean`.
- `lean/HopfWitness.lean`: rebuilt copy.
- Data: `converse_counterexamples.json`, `dich_*.json`.
- `ci.sh`: about 12 s; with `FULL=1`, about 90 s.
