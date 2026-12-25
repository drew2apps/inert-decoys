# check `sign-lemmas-and-witnesses`: independent check of study `sign-lemmas-and-witnesses` (hardening the decoy results)


Target: `./results/sign-lemmas-and-witnesses/` (read only), with study `decoy-criterion`'s folder and check `decoy-criterion`'s review as context.
check `sign-lemmas-and-witnesses` wrote only to `checks/sign-lemmas-and-witnesses/`. One core was used throughout, except that one forged Lean test
(a full Cauchy–Binet sum for a mutated NINE_R) reached 6.2 GB and was killed by the OOM killer. It was replaced by a
one-chunk version. The concurrent independent check's process kept running.

**Independence.** check `sign-lemmas-and-witnesses` does not import study code. `check_poly.py` re-types NINE and NINE_R from the chemistry and
computes every coefficient a_k as a sum of principal minors, with no Cauchy–Binet. `check_bt.py` computes the BT and
Lyapunov coefficients with Fractions, in elimination coordinates from the RREF of the conservation laws. Study H uses
an orthogonal projection. `check_beyond.py` has its own SBML-extraction parser, its own Routh test and its own
transversality computation. `flint` is used only for numeric characteristic polynomials. The three `.pkl` files in
`beyond/` were audited with pickletools: their only globals are sympy `Add/Mul/Pow/Integer/Symbol`. check `sign-lemmas-and-witnesses` did not need
to load them.

## Headline

1. **H1 holds and is strengthened.** The study's Lean library rebuilds (2 min 24 s, peak 3.7 GB). The forgeries are
 refused, the flip is rejected, and all 29 theorems use at most `propext`. Every literal (a5, a6 of NINE, a6 of
 NINE_R, and the PME/PMppF/PA5 certificates) equals check `sign-lemmas-and-witnesses`'s independent principal-minor computation exactly. check `sign-lemmas-and-witnesses` added
 a kernel check that the hand-typed convex flux parametrisation is a steady-state flux (`fluxSS_NINE`,
 `fluxSS_NINER`). check `sign-lemmas-and-witnesses` also added 7 forged inputs plus Kronecker aliasing tests (§H1). Both hand-argued steps get an
 exact proof below.
2. **H2 is now kernel-checked.** check `sign-lemmas-and-witnesses` kernel-checked `coeffF NINE_R 6 = a6NINER` from the reaction list. This uses 42 chunk
 theorems and a chaining proof (`lean_chain/`), with axioms `propext, Quot.sound`. The NINE_R sign lemmas are
 restated about `coeffF NINE_R 6` (five `*_NINER_net` theorems). The 40-point check is no longer needed. As the brief says, it was
 never a proof. An exact symbolic expansion (principal minors, own encoding) also agrees term for term (400 terms,
 112 negative).
3. **H3 holds.** Two witnesses were rebuilt in Lean (5 s / 0.97 GB and 7 s / 1.08 GB). All 14 were re-checked
 independently in Python, and the reactions in each certificate match check `sign-lemmas-and-witnesses`'s typed network. The results are exact:
 (λ²+ω²) divides, the rest is Routh-stable, and Re dλ/dα < 0 at all 14. The transversality sign convention is right.
 check `sign-lemmas-and-witnesses` added 10 spot and forged tests of `WitLib`.
4. **H4: a and b hold; the "BT type" claim fails as worded (W).** check `sign-lemmas-and-witnesses`'s a/b equals the study's exactly at the example and
 at all 21 survey points. sign(ab) also agrees. **But a and b are affine in kon, the binder's on-rate, which is not
 fixed by (α, β).** At 5 of 21 survey points sign(ab) changes inside the realisable interval kon ∈ (0, β/x_X). At all
 5 the exact l1 at ω = 10⁻⁷ flips sign with kon, at the same core state and the same (α, β, ω). So "ab < 0 at 4/21,
 ab > 0 at 17/21" describes the realisation kon = β/(2x_X), not the binder. At the main example sign(ab) < 0 for
 every kon, and check `sign-lemmas-and-witnesses`'s exact l1 < 0 at ω = 1/2000 … 1/30 with the rest Routh-stable. "Lyapunov sign = sign(ab) near BT"
 is Kuznetsov's BT normal-form theorem, so KH6 is a consistency check, not evidence.
5. **H5: mostly holds; one claim is false (W).** All 8 census witnesses and the published-Markevich witness on
 M_MKP3 rebuild with check `sign-lemmas-and-witnesses` code and a different binder realisation. check `sign-lemmas-and-witnesses` adds transversality, which the study's
 `exact_witness` never checked. The conservation-law counts are confirmed (22 open systems). **"3-site: some decoy
 fires at every saddle" and "M2E, M1F fire at all saddles" are false.** check `sign-lemmas-and-witnesses` found an exact 3-site saddle where no
 species satisfies p0 r0 < 0 and W > 0 (`nsite3_nofire_saddle.json`). In check `sign-lemmas-and-witnesses`'s sample, M2E and M1F fire at 96 of
 100 saddles. Markevich with all rate constants: 39/39 saddles fire (consistent). Published Markevich: r0 > 0 and
 W > 0 at all 309 saddles among 1,500 random states (consistent, not a proof).
6. **Prior art.** Adding binding sites to a clock tunes or switches its oscillation through retroactivity (Jayanthi &
 Del Vecchio). Substrate competition turns bistable ERK dual phosphorylation into an oscillator (Liu, Kevrekidis &
 Shvartsman 2011). A fold of a bistable dual-futile-cycle layer plus one more variable gives a BT point in the
 truncated MAPK cascade (Hell & Rendall, arXiv 1509.02667; nondegeneracy not verified there). The quadrant criterion
 and Theorem D in its general form were not found.

## H1: NINE Lean library

**Rebuild.** `lean/build_seq.sh` on check `sign-lemmas-and-witnesses`'s copy: SignLib … NineRSigns all exit 0. NineA5 peaks at 3.73 GB, NineA6 at
2.60 GB. `Forge.lean` refuses everything and `Flip.lean` is rejected. The audit over all `HSign` theorems in check `sign-lemmas-and-witnesses`'s
environment (`lean_chain/CheckAudit.lean`, generated from the environment, 128 theorems) gives 26 with no axioms, 96
with `[propext]` and 6 with `[propext, Quot.sound]` (check `sign-lemmas-and-witnesses`'s chain and its five consequences, from
`simp only [List.foldl_append]`).
There is no `sorryAx`, `Classical.choice` or `Lean.ofReduceBool`.

**What is derived from the reactions and what is supplied.**
- Derived in the kernel: N and Y (from `nineRx`), all species and reaction subsets, the integer minors, and the
 polynomial products. So `coeffF NINE k` is computed from the reaction list.
- Supplied by hand: the convex flux assignment `NINE.flux` / `NINE_R.flux` in `Nets.lean`. The study never checked it.
 check **`sign-lemmas-and-witnesses` added `fluxSS_NINE` and `fluxSS_NINER`**: N · flux = 0 as polynomials, kernel-checked. A mutated assignment is
 refused.
- Still by hand: that these fluxes parametrise *every* positive steady state. ker N ∩ ℝ₊ has dimension 2 for NINE
 (two cycles) and 6 for NINE_R (two cycles and four reversible pairs). The a_k are homogeneous in the fluxes, so
 scaling the first cycle to 1 keeps signs. The argument is correct.
- Statement reading: `at0 7` is h_MpE, `at0 9` is h_MpF, `dvar 6` is h_ME, `dvar 8` is h_MppF, and the multipliers
 `var 1 + var 4` (hM+hE) and `var 3 + var 5` (hMpp+hF) are correct. For NINE_R the indices 10–13 and 5, 8 are also
 right. None of the statements is vacuous: `allPos` requires a nonempty list, and each identity contains the
 nontrivial terms.
- Reading "a6|_{h_X=0} > 0" as "clamped r0 > 0" is correct. Column X = 0 gives p|_{h_X=0} = λ r_X. a7 = a8 = a9 ≡ 0
 (check `sign-lemmas-and-witnesses` exact: E_7, E_8, E_9 vanish identically), so r_X = λ² r_red with r_red(0) = a6|_{h_X=0}.
- The never-ME logic is right: if a6|0 > 0, then ∂a6 = (P + a6|0)/(hM+hE) > 0, so a6 = a6|0 + hME ∂a6 > 0. At a
 saddle (a6 < 0) the clamp is therefore ≤ 0. Lemma A5 is right too: with f, c1, c3, P > 0, a6 ≥ 0 makes the
 right-hand side positive.
- check `sign-lemmas-and-witnesses`'s Python (`t_h1_ids.py`, own a5 and a6) reproduces every count: clamps 8/0 and 128/0, identities 29/0 and
 464/0, A5 474/0, negatives 7 and 112 (all containing hMpE·hMpF). Every certificate literal equals check `sign-lemmas-and-witnesses`'s polynomial.

**Hand step 1: the coefficient formula (exact argument).** Write the columns of λI − J as λe_j − J_j. By
multilinearity, det(λI − J) = Σ_S (−1)^{|S|} λ^{n−|S|} det J[S,S], where S is the set of columns in which −J_j was
chosen. So a_k = (−1)^k Σ_{|S|=k} det J[S,S]. For mass action, J = N diag(v) Yᵀ diag(h), so
J[S,S] = N[S,:] diag(v) Y[S,:]ᵀ diag(h_S). Cauchy–Binet for a (k×m)(m×k) product gives
det J[S,S] = Π_{s∈S} h_s Σ_{|R|=k} det N[S,R] det Y[S,R] Π_{r∈R} v_r. The row orders of N and Y match in `coeffB`, so
the order of R does not matter. check `sign-lemmas-and-witnesses` cross-checked the principal-minor form alone (no Cauchy–Binet) against the
kernel literals, for all a_k of both networks.
*Kernel plan.* (a) Give `Poly` an evaluation semantics `eval : Poly → (Fin nv → ℤ) → ℤ`. Prove `ins/add/mul/scale/at0/dvar`
sound by list induction; this is about 200 lines of core Lean. (b) In Mathlib, prove that `coeffF` equals
`(charpoly J).coeff`. The principal-minor expansion of the characteristic polynomial and Cauchy–Binet are needed.
Check Mathlib for both by name before writing them. If they are missing, the multilinearity argument above is a
few hundred lines. Alternatively, avoid Cauchy–Binet: compute `det J[S,S]` by Laplace expansion over `Poly` entries in
the kernel. check `sign-lemmas-and-witnesses`'s Python shows this is cheap for k = 6.

**Hand step 2: Kronecker injectivity (exact argument).** `enc bits W p` is evaluation at x_j = B^{W_j} with B = 2^bits,
so Σ_t s_t Π enc(f) = Q(B^{W}) for Q = Σ_t s_t Π f. This holds term by term, whatever the order of the list. The box
check (per-product sums of per-factor maximal degrees < rad_j) puts every exponent of Q in the box. Mixed radix makes
m ↦ posn(m) a bijection from the box onto [0, Π rad), so Q(B^W) = Σ_j c_j B^j with distinct j. The l1 check gives
2|c_j| < B. If Q ≠ 0, let j* be the top nonzero digit. Then |Σ_{j<j*} c_j B^j| ≤ ((B−1)/2)(B^{j*} − 1)/(B − 1) < B^{j*}
≤ |c_{j*}| B^{j*}, so Q(B^W) ≠ 0. Hence enc = 0 implies Q = 0. All three checks are needed: check `sign-lemmas-and-witnesses`'s G3 and G4 show
false identities whose enc is 0, which `idOK` refuses through the bound and the box respectively.
*Kernel plan:* about 150 lines once (a) above exists.

check **`sign-lemmas-and-witnesses` forged inputs** (`lean_chain/CheckTie.lean`, all refused or as stated). G0: a non-steady-state flux assignment
fails `fluxSS`. G1: NINE with flux 0 changed gives a different a6. G2: NINE_R with the MpE→Mpp+E flux changed fails at
chunk 9 (one chunk only, for memory). G3: x₁ − 2⁹, whose enc is 0, is refused (coefficient bound). G4: x₀² − x₁, whose
enc is 0 at radix 2, is refused (box). G5: a monomial of the wrong length is refused. G6: the NINE_R clamp at the
wrong index (ME) is not positive.

**Replacement text** (REPORT item 2, last sentence): "Lemma A5 for NINE_R holds with the flux-weighted multiplier
C1 = (1+r1)(hM+hE+hME), C3 = (f+r3)(hMpp+hF+hMppF): C1·C3·a5 − a6(C1+C3) has 15,504 terms, none negative (check `decoy-criterion` and
check `sign-lemmas-and-witnesses`, independently, exact, independently checked). The NINE multiplier f·c1·c3 leaves 96 negative terms out of 7,056 and is the wrong
weight. Not in Lean. A Kronecker certificate needs a box of 1.05 M positions, which is feasible in principle but
was not attempted for memory reasons."

## H2: link of the NINE_R literal to the network

- Exact symbolic expansion (`t_h2_exact.py`): own encoding and principal minors. It gives a1…a9 term counts
 [24, 207, 824, 1556, 1248, 400, 0, 0, 0], and a6 equals the `a6NINER` literal (400 terms, 112 negative). For
 NINE, a5 and a6 equal the literals. This is a proof of the link by exact expansion (exact, independently checked: two independent exact
 implementations).
- **Kernel (kernel-checked, new).** `gen_ninerchain.py` splits the 84 species subsets into 42 chunks of 2. Partial sums
 `LR0…LR41` come from check `sign-lemmas-and-witnesses`'s principal-minor code, so a wrong literal would simply be refused.
 `chainR_j : chR_j.foldl stR LR_{j−1} = LR_j` is proved by `decide +kernel` (about 1.1–2.0 GB each).
 `coeffB_foldl` (rfl), `masksR` (decide) and `List.foldl_append` give `a6NINER_eq : coeffF NINE_R 6 = a6NINER`.
 Times: base file 406 s (literal elaboration), chunks 6 min 23 s in total.
- `clampMpE_NINER_net`, `clampMpF_NINER_net`, `a6neg_NINER_net`, `neverME_NINER_net` and `neverMppF_NINER_net` now
 state study `sign-lemmas-and-witnesses`'s NINE_R lemmas about `coeffF NINE_R 6` (kernel-checked in `CheckTie.lean`).
- On the brief's question: 40 random points are not a proof, and Schwartz–Zippel is probabilistic. It does not
 matter now, because the link is exact (B) and kernel-checked (A).

## H3: the 14 witnesses

- Rebuilt `WitLib`, `Wit_NINE_MpE` (5 s, 0.97 GB) and `Wit_NINER_M` (7 s, 1.08 GB). `WForge` refuses everything and
 `WFlip` is rejected. The study's audit shows no axioms.
- `t_h3_wit.py` parses each certificate from the Lean source. For all 14 it checks: the reaction multiset
 (reactant, net) equals check `sign-lemmas-and-witnesses`'s typed NINE/NINE_R + X + Z ⇌ XZ; N·FL = 0; zero multiplicity 4; (λ² + ω²) divides
 exactly; the quotient is proportional (positive factor) to the certificate's G and Routh-stable (own Routh);
 Re dλ/dα < 0 from check `sign-lemmas-and-witnesses`'s own Q1-based formula.
- check `sign-lemmas-and-witnesses` spot and forged tests (`wit/CheckWForge.lean`, all as stated): Bareiss determinants with forced row swaps (−1, −1,
 −5, −210, 0); the Hurwitz test refuses λ³+λ²+λ+2 and accepts (λ+1)³; R computed with the wrong `keep` is refused;
 claiming c+1 laws is refused; a non-steady-state flux is refused.
- **Hand steps.**
 - *Identity from n+1 values:* both sides have degree ≤ n (`Q.length ≤ n+1` is checked, and det(tL1D − L2A) has
 degree n), so agreement at t = 0…n forces equality. Exact.
 - *J vs certificate:* det(λL1D − L2A) = L1ⁿ ΠXA · det(λ − J) with J = (L2/L1)A D⁻¹. A positive factor, correct.
 - *Conservation:* c independent left null vectors plus exact multiplicity c of the zero root of the characteristic
 polynomial (G(0) > 0) give rank N = n − c. The spectrum on the stoichiometric class is then ±iω together with the
 roots of G. Correct.
 - *Routh–Hurwitz:* standard. **Kernel plan:** replace it with a Lyapunov certificate. Give a rational P ≻ 0 with
 CᵀP + PC ≺ 0 for the companion matrix C of G, and check both definiteness claims by exact LDLᵀ in the kernel. The
 remaining lemma is short: if Cv = λv, then v*(CᵀP + PC)v = 2Re λ · v*Pv < 0. This removes Routh–Hurwitz entirely.
 - *Transversality:* on F(λ, α) = 0 at a simple root, dλ/dα = −F_α/F_λ = −λ r_X(λ)/F′(λ) (Q1; check `decoy-criterion` exact, independently checked; simple
 roots of polynomials are analytic in the coefficients). Re(iω r(iω)·conj F′(iω)) > 0 ⇔ Re dλ/dα < 0. `transNum` matches:
 iω·R(iω) ∝ (−ωn·Im r) + i(ωn·Re r), and the wd powers are positive. **The definition is correct.**
 - *Parameter:* α varies with β fixed when total Z varies at fixed kon and koff. The core state and x_X are unchanged,
 so this is a genuine one-parameter family of the system. It is a family of conserved totals, not a family of rate
 constants. Say so in the text.

## H4: Bogdanov–Takens point and Lyapunov coefficients

- **a, b recomputed** (`t_h4_bt.py`). The formulas are Kuznetsov's (Elements of Applied Bifurcation Theory, 3rd ed.,
 §8.4): a = ½⟨p1, B(q0,q0)⟩, b = ⟨p0, B(q0,q0)⟩ + ⟨p1, B(q0,q1)⟩. They are invariant under q1 → q1 + κq0, and only
 a/b and sign(ab) are invariant under rescaling q0. In check `sign-lemmas-and-witnesses`'s coordinates and normalisation, a = −304/1529499 and
 b = 7318768340/779789063667. **a/b = −38747308/1829692085, exactly the study's ratio**, and sign(ab) = −1.
- **Realisation dependence (new).** The reduced Jacobian depends only on (α, β), but the Hessian contains −kon·dx·dxz.
 So a and b are affine in kon on kon ∈ (0, β/x_X) (verified exactly at 4 values). At the example,
 a(kon) = −(44992/1529499)·kon (a → 0 as kon → 0, a degenerate limit) and b > 0 on the whole interval, so ab < 0 for
 every realisation. On the 21 survey points (`t_h4_survey.py`, `h4_survey.json`), a/b matches the study exactly at
 21/21. sign(ab) **changes inside the interval at 5/21**: NINE Mpp (twice), NINE MpE (at 3.5·10⁻⁴·kmax), NINE Mp,
 NINE Mpp and NINE_R MpE. At all 5 (`t_h4_flip.py`), the exact l1 at ω = 10⁻⁷ on either side of the crossing has the
 sign of ab: +1 on one side, −1 on the other. At ω = 10⁻⁴ two points had not yet entered the BT regime. **So the
 criticality of the decoy Hopf depends on kon, not only on the core state and (α, β).**
- **sign(l1) = sign(ab) near BT** is the standard result. In the normal form ẏ1 = y2, ẏ2 = β1 + β2 y1 + y1² + s y1 y2 with
 s = sign(ab), the Hopf branch is supercritical exactly when s = −1 (Kuznetsov §8.4.2). The 21/21 (KH6) agreement is
 a correctness check of the code, not new evidence.
- **Example, Hopf curve** (`t_h4_hopfrest.py`, exact). At ω = 1/2000, 1/500, 1/100 and 1/30 with the study's
 realisation: (λ²+ω²) divides the reduced 7×7 characteristic polynomial, the rest is Routh-stable and l1 < 0
 (exact Gaussian-rational arithmetic). l1 < 0 also holds at kon = 0.1, 0.5 and 0.9·kmax. The magnitudes of l1 depend
 on the normalisation of q (scaling q by s multiplies l1 by |s|²), so the study's −240 … −0.027 and check `sign-lemmas-and-witnesses`'s −4226 …
 −0.33 are both fine; only the sign is meaningful. "Supercritical; stable cycle born" is therefore exact in sign
 (two implementations: study mpmath and check `sign-lemmas-and-witnesses` exact). The cycle itself rests on the Hopf theorem plus simulation (D).
- **BT unfolding:** for G(λ) = (λ+β)p_red + α r_red, c0 = βp0 + αr0 and c1 = p0 + βp1 + αr1, so
 det ∂(c0,c1)/∂(α,β) = r0p1 − p0r1 = W. This is the right transversality quantity, up to the triangular change to
 (det, tr) of the centre block (written proof).

**Replacement text** (REPORT item 4, "both kinds occur"): "Normal-form coefficients a and b are affine in the binder's
on-rate kon at fixed (α, β), so the BT type is a property of the realisation (core state, α, β, kon). With
kon = β/(2x_X): ab < 0 at 4/21 random BT points and ab > 0 at 17/21. At 5/21, sign(ab) changes as kon ranges over
(0, β/x_X), and the exact l1 on the nearby Hopf curve changes sign with it (check `sign-lemmas-and-witnesses`). At study `decoy-criterion`'s example, ab < 0 for
every kon: the decoy Hopf is supercritical for every realisation."

## H5: beyond NINE

- **Census** (`t_h5.py`, `h5_census.json`). check `sign-lemmas-and-witnesses` parses `data/extraction.json` itself (alpha = reactant exponents,
 nu = net change) and counts conservation laws as the dimension of the left null space of N.
 - 32 models have stored pairs. **BIOMD0000000880 is not checked** (stored k has 15 entries for 13 reactions); the
 study reports it in its JSON but not in REPORT.md.
 - BIOMD0000000035 has 2 laws but neither stored point has p0 < 0.
 - 22 models have 0 laws.
 - 8 models (26, 28, 30, 46, 539, 646, 870, 871) have laws and a stored point with p0 < 0. The fired set equals the
 study's at every one of the 30 points with p0 < 0. All 8 witnesses rebuild with check `sign-lemmas-and-witnesses` code and kon = β/(3x_X), with
 Q1 exact, exact (λ²+ω²) factor, extended zero multiplicity c+1, the rest Routh-stable, and **Re dλ/dα < 0
 (new; study `sign-lemmas-and-witnesses`'s `exact_witness` has no transversality check, so the study's "Hopf witness" there was
 "simple pair + rest stable" only)**.
- **Markevich, published constants + decoy on M_MKP3.** Study's state, re-verified as a steady state with check `sign-lemmas-and-witnesses`'s parse
 (k equal to the published k). ω = 1/1000. ok = True, including transversality (Re dλ/dα < 0).
- **Published Markevich, r0 > 0 and W > 0** (`t_h5_pub.py`). Over 1,500 random free states
 (M, MAPKK, MKP3 ∈ 2^[−14,18]·[1/15, 15], wider than the study's grid), each re-verified exactly: r0 > 0 for M_MKP3,
 Mp_MAPKK and Mp_MKP3 at all states, and W > 0 at all 309 saddles. This is consistent with the study's 19/18/16-term
 certificates (one implementation; check `sign-lemmas-and-witnesses` did not re-derive them) and is not a proof of W > 0.
- **Markevich, all rate constants** (`t_h5b.py`, own LP-based flux sampler, seed 5). 39 saddles, 39 fire;
 Mp_MAPKK, Mp_MKP3 and M_MKP3 fire at all 39; r0 > 0 with W ≤ 0 never occurs. Witness on M_MKP3: ok, transversal.
- **3-site cycle: FALSE as stated** (`t_h5b.py nsite3 300 11`, `t_h5_nofire.py`, `nsite3_nofire_saddle.json`).
 - 100 saddles, 99 fire. At the exact saddle x = (2/5, 1/2, 10, 8, 4/3, 2, 4, 3/2, 3/20, 1/6, 14, 1/16) with fluxes
 50 (E side) and 1 (F side), no species fires: E, M2E and M1F have r0 > 0 but W < 0, and all others have r0 < 0.
 - M2E and M1F have r0 > 0 at 100/100 saddles but fire at 96/100. M0E and M3F never fire (r0 > 0 never), as the study
 says.
 - Pairs with r0 > 0 and W ≤ 0: 13 of 1,200 (study: 2 of 1,056).
 - Exact Hopf witness with the decoy on M0: ok, transversal.
 - "As expected now that the 3-site cycle has its own Hopf points" is a heuristic. W < 0 implies p1* < 0 at the fold
 state (Theorem D), which says nothing about Hopf points.
 - *Replacement:* "3-site cycle (100 random saddles, check `sign-lemmas-and-witnesses` sampler; 88 in study `sign-lemmas-and-witnesses`): some decoy satisfies the Theorem D
 conditions at 99/100 (study: 88/88). There is an exact saddle where none does (check `sign-lemmas-and-witnesses`). M2E and M1F have r0 > 0 at
 every sampled saddle and fire at 96/100; the rest fail W > 0, where the fold state has p1* < 0. M0E and M3F never
 fire."
- *Replacement for the census bullet:* "Of the 32 stored two-point witnesses, 31 are checkable (880 has a k-length
 mismatch). 30 have a point with p0 < 0. Of these, 22 have no conservation law, so Theorem D does not apply, and 8
 have one. All 8 fire, each with an exact decoy Hopf witness (simple pair, rest Hurwitz-stable, Q1 exact, Re dλ/dα < 0;
 study `sign-lemmas-and-witnesses` and check `sign-lemmas-and-witnesses` independently). BIOMD0000000035 has conservation laws but no stored point with p0 < 0."

## Prior art (short search, 3 queries; abstracts and snippets only, so treat as leads)

- Jayanthi & Del Vecchio, "Tuning genetic clocks employing DNA binding sites", PLoS ONE 7:e41019 (2012), and the ACC
 2011 version. Added DNA binding sites (an inert decoy) act through retroactivity and the timescales to switch an
 activator–repressor clock on or off and tune its period; the ACC paper speaks of a supercritical Hopf. This is the
 closest "inert binder creates or destroys oscillation" precedent. Their base system is a clock, not a bistable
 switch.
- Liu, Kevrekidis & Shvartsman, Biophys J 101:2572 (2011). Competition of substrates for the enzymes of a bistable
 dual-phosphorylation module gives oscillations, and the oscillations depend on bistability. The mechanism is close.
 Their competitor is degraded under ERK control, which is a feedback, not an inert binder.
- Hell & Rendall, "Sustained oscillations in the MAP kinase cascade" (arXiv 1509.02667). In the truncated MAPK cascade
 a zero eigenvalue at a fold plus a second zero from a one-parameter family gives the algebraic BT condition. BT.1–3
 are explicitly not verified. Structurally this is the nearest precedent for Theorem D's "fold → double zero".
- Already in the project: Suwanmajo & Krishnan 2018 and Marrone, Sepulchre & Ventura 2023 (check `decoy-criterion`). After Z is
 eliminated, a slow, reversible enzyme inactivation in the dual futile cycle is exactly the decoy on E/F.
- Nothing was found for: the exact second-quadrant criterion, Theorem D (fold-state identity W = (r0 − p0)p1*), or the
 realisation dependence of the decoy BT type.

## Proposed CLAIMS.md rows

| claim | status | evidence |
|---|---|---|
| NINE: a6\|hMpE=0, a6\|hMpF=0 positive; never-ME/MppF identities; a6 negatives contain hMpE·hMpF; Lemma A5 | **A** from the reaction list (Cauchy–Binet, list semantics and Kronecker by hand, exact arguments in check `sign-lemmas-and-witnesses` §H1) + **B** (check `sign-lemmas-and-witnesses` independent principal minors) | study `lean/`; check `sign-lemmas-and-witnesses` `t_h1_ids.py`, rebuild |
| Convex flux parametrisation is a steady-state flux (NINE, NINE_R) | **A** (check `sign-lemmas-and-witnesses` `fluxSS_*`) | `lean_chain/CheckTie.lean` |
| a6 of NINE_R = `a6NINER` (400 terms, 112 negative) | **A** (check `sign-lemmas-and-witnesses` chain, 42+1 theorems) + **B** (check `sign-lemmas-and-witnesses` exact expansion) | `lean_chain/`, `t_h2_exact.py` |
| NINE_R clamps, never-ME/MppF, negatives contain hMpE·hMpF | **A** (study `sign-lemmas-and-witnesses` on the literal + check `sign-lemmas-and-witnesses` tie) | `CheckTie.lean` |
| NINE_R Lemma A5 with C1 = (1+r1)c1, C3 = (f+r3)c3: 15,504 terms, none negative | **B** (check `decoy-criterion`, check `sign-lemmas-and-witnesses`) | `t_h1_ids.py` |
| 14 witnesses: simple ±iω, rest stable, Re dλ/dα < 0 | **A** (polynomial identity, RH, IFT and Q1 by hand) + **B** (check `sign-lemmas-and-witnesses` Python, all 14) | `witness/`, `t_h3_wit.py` |
| Example double zero is a nondegenerate BT; ab < 0 for every kon ∈ (0, 1/74) | **B** (a/b two implementations) + D-exact (affine-in-kon scan, check `sign-lemmas-and-witnesses`) | `t_h4_bt.py` |
| Example: supercritical Hopf along the curve (l1 < 0 at ω = 1/2000…1/30, rest Routh-stable) | **B** for sign (study mpmath + check `sign-lemmas-and-witnesses` exact); cycle by Hopf theorem + simulation D | `t_h4_hopfrest.py` |
| "sign l1 = sign ab near BT" | **C** (Kuznetsov §8.4; known theorem) | — |
| "ab < 0 at 4/21, ab > 0 at 17/21" as a property of the binder | **W** → replace: type depends on kon; sign flips inside (0, β/x_X) at 5/21, with l1 flipping (exact, ω = 10⁻⁷) | `t_h4_survey.py`, `t_h4_flip.py` |
| 3-site: some decoy fires at every saddle; M2E, M1F at all saddles | **W** (exact counterexample) → D-exact replacement above | `nsite3_nofire_saddle.json` |
| Markevich, all rates: every sampled saddle fires; Mp_MAPKK, Mp_MKP3, M_MKP3 always | D-exact (two independent samplers: 42/42, 39/39) | `t_h5b.py` |
| Published Markevich: r0 > 0 (3 decoys) at every positive steady state | D-exact (study, one implementation) + check `sign-lemmas-and-witnesses` sampling consistent (1,500 states) | `t_h5_pub.py` |
| Published Markevich: W > 0 at every saddle | open (grid 688/688, check `sign-lemmas-and-witnesses` random 309/309) | — |
| Exact decoy Hopf witnesses incl. transversality: published Markevich + M_MKP3; 8 census switches; 3-site M0; Markevich all-rates M_MKP3 | **B** (study + check `sign-lemmas-and-witnesses`, different kon; transversality check `sign-lemmas-and-witnesses` only) | `t_h5.py`, `t_h5b.py` |
| Census: 8/8 models with a law and a p0 < 0 point fire; 22 open systems; 035 no p0 < 0 point; 880 unchecked | **B** | `h5_census.json` |

## CI

`ci.sh` runs in a few seconds of wall time here (all well under 3 min). It covers the exact expansions and literal
equality, the H1 identities, all 14 witnesses, BT a/b and kon dependence, the survey and flips, Hopf-curve
exactness, the 3-site counterexample, and the census and Markevich witnesses. `./ci.sh --lean` adds the study library
rebuild, the NINE_R chain, the tie, forgeries and audit, and the check `sign-lemmas-and-witnesses` witness tests: about 15 min, peak 3.7 GB, one
Lean process at a time.

## Next steps (ordered)

1. Fix REPORT items 2, 4 and 5 with the replacement texts above. Add transversality to `thmD.exact_witness`.
2. Remove the Lean hand steps. Add a `Poly` evaluation semantics with soundness lemmas and the Kronecker lemma (pure
 core). Prove the principal-minor / Cauchy–Binet link in Mathlib, or switch to principal minors by Laplace
 expansion in the kernel. Use Lyapunov certificates in place of Routh–Hurwitz.
3. BT: describe the set of kon where ab < 0 (a and b affine, so this is one inequality per point), and decide whether
 some core states give ab < 0 for every realisation, as the example does. BT coefficients can be kernel-checked
 easily from supplied generalised eigenvectors.
4. 3-site: characterise the W < 0 folds (p1* < 0). Theorem D's route is not universal there.
5. Before writing a paper: read Jayanthi–Del Vecchio, Liu–Kevrekidis–Shvartsman and Hell–Rendall in full. The
 novelty case rests on the exact criterion, Theorem D and the realisation dependence, not on "decoys make
 oscillators".
