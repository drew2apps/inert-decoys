# Computer-assisted statements and their checks

Every statement of the four papers that rests on a computation, with the item of this package that rechecks it and its
mode: **q** = in `--quick` (and in `--full`), **f** = in `--full` only, **—** = not in this package (reason given).
Numbers refer to the current versions of the papers: **I** = "Which inert decoys make the dual futile cycle
oscillate?", **II** = "Where the dual futile cycle cannot oscillate", **III** = "When does one slow decoy create a
purely imaginary eigenvalue pair in a bistable switch?" (general theory, with its supplement), **IV** = "Three sites is
the threshold for Hopf bifurcation in sequential distributive phosphorylation".  Run an item with
`python3 -I verify_all.py --only ID`; `--list` gives time and memory estimates.

Kinds of computation: exact certificates (identities, coefficient signs, chart images), rigorous enclosures (ball or
interval arithmetic), and evidence (finitely many points or floating point; never used in a proof).  Evidence items are
marked *(evidence)*.

## Paper I

### Section 2 (setting, the decoy-free cycle)

| statement | check | mode |
|---|---|---|
| Thm 2.1 (no imaginary pair in any of the 16 binding variants): chart polynomials c1..c4, P5, P6, N5, N6, N6P5 − N5P6, Δ2, Δ3, Δ4 (3,961,080 terms), B2+ (1,851,346) nonnegative with a term free of R1..R4; T (79,847,380 terms, 666 negative) = ½(R + S) with 666 squares; DFC face of T 851,372 terms; identities (H25), (H5), (root) | `nohopf` | q |
| Thm 2.1: second implementation (own model, own reduction, own chart order, R = 2T − S in full) | `nohopf-impl2`; `nohopf` also compares the chart polynomials with exact characteristic polynomials at 8 random states | f / q |
| Thm 2.1, Lean: DFC characteristic polynomial and all its positivity facts (T 851,372 terms); DFC_R characteristic polynomial, c1..c4, P5, P6, N5, N6, N6P5 − N5P6, Δ2, Δ3 | `lean` | f |
| Lemma 2.2 (A5): 15,504-term certificate (DFC_R flux chart), 474 terms at ρ = 0 | `sign-lemmas` (two builders); Lean for DFC: `lean` | q / f |
| Lemma 2.3 (stability ⇔ a6 > 0): positivity in (H5) | `nohopf` | q |
| Cor. 2.4 (regular): stable states exist | `stable` | q |
| Example 2.5: p0 = −19, r0 = 19/2, W = 13357/2, (α0, β0) = (2/37, 1/37), realisation Z_tot = 16, x_XZ = 8, K_d = 2, totals (85/4, 16, 6); r0 < 0 for ME; the five other roots stable | `BT` | q |

### Section 3 (oscillation)

| statement | check | mode |
|---|---|---|
| Cor. 3.1 (dfc): r0 for MpE has 8 positive terms in DFC; every negative monomial of a6 in DFC_R contains hMpE and hMpF | `sign-lemmas` | q |
| Prop. 3.2 (BT): (H1)–(H3), a/b = −38747308/1829692085, ab < 0 for every admissible kon; independent implementation | `BT` | q |
| Remark after Prop. 3.2: sign of ab changes inside the kon interval at random double-zero points | — *(evidence; random survey, not reproduced)* | — |
| Prop. 3.3 (stable): 29 exact points, ten combinations, simple pair, rest and core Hurwitz, transversal; 92.5 %–99.9998 % | `stable` | q |
| Prop. 3.3: 21 of the 29 points in Lean | `lean` | f |
| Thm 3.5 (relax): (G3)–(G5), ξ1 = 1.0874138…, u1 = 6.8357553…, ξ2 = 2.4684069…, u2 = 8.6857424… (the printed digits are checked to be correct truncations of the balls), wedge (16, 2) with ends 1.45782… and 2.07864…, non-empty for Z_tot > 11.0379…, T0 enclosure | `relax` | q |
| Thm 3.5: T0 ∈ [82.4756, 82.5606] | `relax-T0` | f |
| Thm 3.5: (G6) by validated transport (local exit, Krawczyk basins, Hermite tubes), planted faults | `relax-transport` | f |
| Thm 3.5: (G6) from the layer certificates | II Thm 4.3 and Prop. 4.4: `layer`, `layer-all`, `slowflow` | q / f |
| Remark after Thm 3.5: independent T0 ∈ [82.5179445, 82.5179648] (computed [82.51794456, 82.51796479], so the printed interval is an outward rounding; other coordinates, exact resultants, another interval library) | `relax-indep` | f |
| Remark after Thm 3.5: the layer problem is not orthant-monotone in any of the 39 coordinate systems | — *(the exact sign-pattern scans `checks/relax/landing/monotone.py`, `monotone2.py` are included but not wired into an item: their output lists the indefinite entries and has to be read)* | — |
| Example 3.6 (second): graph property, two simple critical points, signs of du/dξ, extent (G4), ξ1 = 0.5101932…, u1 = 7.3687401…, ξ2 = 1.5899709…, u2 = 10.1840291…, wedge non-empty for Z_tot > 12.4274584… (printed digits checked as truncations of the balls) | `second` | q |
| Example 3.6: (G6) by validated transport | `second-transport` | f |
| Thm 3.7 (orbit): validated contraction of the return map, period enclosure, planted faults | `orbit` | f |
| Thm 3.7, remark: the method fails at ε = 1/10 | — *(a failed run; not reproduced)* | — |
| ε·period values at ε = 10⁻²…10⁻⁵; Figures 1–4 | — *(numerical integration, evidence)* | — |
| Prop. 3.8 (design): the model is BIOMD0000000026 with the binder, every published constant the exact decimal it is written as (kon = 1/6250 nM⁻¹s⁻¹, koff = 283/312500 s⁻¹ in (a); kon = 1/62500, koff = 479/12500000 in (b)) | `design`, `lyapunov` (both build it; a control converts through binary doubles and must fail) | q |
| Prop. 3.8: Hopf points by Liu's criterion in balls (brackets of width < 10⁻²⁰), crossing directions, printed digits | `design` | q |
| Prop. 3.8: the other certificate at all four points: Krawczyk enclosure of (x, D_T, u, ω), the characteristic polynomial divided by z² + ω² with a Hurwitz quotient, d Re λ/dD_T enclosed away from 0, all nine eigenvalues in disjoint balls with the left eigenvalue matched to iω; its D_T balls overlap the Liu brackets | `lyapunov` | q |
| Prop. 3.8: first Lyapunov coefficients (signs at all four points), Arb enclosures by Kuznetsov's formula in two rational bases; the basis-independent l1/‖Vq‖² enclosures overlap; an independent 60-digit computation by the Hassard–Kazarinoff–Wan formula (own model, full species coordinates) lies inside both enclosures and inside every D_T enclosure | `lyapunov` | q |
| Paragraph after Prop. 3.8 (continuation, Bautin points, ceilings, published totals) | — *(double-precision continuation, evidence)* | — |

### Section 4 (classification)

| statement | check | mode |
|---|---|---|
| Lemma 4.1, (I1) of Lemma 4.8 | `identities` | q |
| Prop. 4.3 (never): 29 terms (DFC), 464 (DFC_R), both mirrors | `sign-lemmas`; Lean for DFC: `lean` | q / f |
| Thm 4.4 (33a), chart (r6chart) of {r6 > 0} bijective | `chart-den` | q |
| Thm 4.4 for DFC: Δ3 (14,085), Δ4 (184,279) of the pencil; Δ5 (1,167,389, 30,388 negative) | `pencil-D1-4` | q |
| Thm 4.4 for DFC: substituted Δ5, 13,550,503 terms, none negative | `pencil-D5-sliced`; `pencil-D5` | q / f |
| Thm 4.4 for DFC_R: Δ3 (698,511; t⁰ 115,321), Δ4 (33,846,152; t⁰ 4,948,694; top 6,531,345) | `pencilR-D3D4` | f |
| Thm 4.4 for DFC_R: 876 slices, 8,134,396,274 terms (64.5 core-hours); second implementation (89.0 core-hours measured: 77.5 for the expansions, 11.5 for the point values) | `33aR` | f |
| Remark after Thm 4.4: no certificate Δ5 − r6 P ≥ 0 (LP margin −328, App. D item 1) | — *(infeasibility of a floating-point LP; not a certificate)* | — |
| Remark after Thm 4.4: about 2·10⁴ exact samples | — *(evidence)* | — |
| Prop. 4.5 (D6pos) for DFC: charts P2, P1a, P1b; second implementation | `D6pos-P2`, `D6pos-P1`, `D6pos-P1b`, `D6pos-ind` | f |
| Prop. 4.5: the three charts of {D6 > 0} are bijections (identities of App. C) | `chart-den` | q |
| Prop. 4.5 for DFC_R | — *(not in this package: programs and logs in `../supplementary/checks/d6-gated`, records in the data archive)* | — |

### Section 5 (multisite cycles), Appendix E

| statement | check | mode |
|---|---|---|
| Lemma 5.1: c_T table, aggregated form, p0 and r0 against characteristic polynomials | `nsite`, `identities` | q |
| Thm 5.2(a): base saddles of Table 4 | `nsite` | q |
| Thm 5.2(b): the identity, symbolic and in full variables | `nsite` | q |
| Thm 5.2(c): Table 5 states strictly non-firing (Sturm isolation), lifts at n = 4, 5, 6, independent route | `nsite`; stored n = 4, 5 witnesses: `nsite-all` | q / f |
| Thm 5.2(d): double zero with (H1)–(H3), ab < 0; padded limit | `nsite` | q |
| Thm 5.2, binding variants: factorisation; lifts with small unbinding fluxes | `nsite` | q |
| Remark after Thm 5.2: both outcomes in the residual case at n = 4, 5 | — *(stored exact witnesses, not wired into an item)* | — |

### Appendix A (proof of Thm 2.1)

| statement | check | mode |
|---|---|---|
| identities (H25), (H5), (root); positivity of all inputs; the chart polynomials agree with exact characteristic polynomials at 8 random states | `nohopf` | q |
| the polynomial chart is a bijection onto the positive steady states | — *(written argument: the chart satisfies the steady-state equations (MA1), (MA2) identically and has the explicit inverse of the text; that (MA1), (MA2) cut out the steady states is from Vassena; not computed by `nohopf`)* | — |

### Appendix B (polynomial inequalities behind Thm 4.10)

| statement | check | mode |
|---|---|---|
| Prop. B.1 (FB) identities | `identities` | q |
| Thm B.6 / Prop. B.1 for DFC: E·Z0, E·K1, E·K2, E·W_ζ on both charts (11.9M, 14.9M, 1,091.1M, 67.1M image terms) | `FB-Z0` (q), `FB-Kc`, `FB-Km1`, `FB-Wz` (f) | q / f |
| Prop. B.1 for DFC, second chart implementation | `FB-Z0-impl2` (q), `FB-Kc-impl2`, `FB-Wz-impl2` (f); `Km1-impl2` (f) is **not yet run (estimate only)**: E·K2 has one implementation in this package | q / f |
| App. D item 2: P_δ ≥ 0 on R0 for DFC (106.2M image terms) *(not used in a proof since version 1.1)* | `R234-i` | f |
| Lemma B.2(i): brackets 217, 1,911, 217 terms (DFC); 2,618, 57,931, 2,618 (DFC_R) | `coefwise` (= `R3-R`) | q |
| Lemma B.2(ii) for DFC: (R3) polynomial on R0 (2.55M + 5.44M image terms); the weaker test fails | `R234-iii` | f |
| Lemma B.2, the identities in the proof | `identities` | q |
| Prop. B.3 and the remark after it: D(q0) < 0 (14,812,669 terms; DFC face 92,865); z0 ≥ δ1 (σ1 155, σ0 190,483) | `dq-orthant` (f), `dq-face` (q), `m1` (q) | q / f |
| Prop. B.3 identities, (window) | `identities` | q |
| Prop. B.4 (face) and Table 3: six certificates | `face-Q3`, `face-U2p`, `face-W4p`, `face-Q1+`, `face-Q1-`, `face-W3` (q); `face-W3-ctl` (f) | q / f |
| Prop. B.4: G_v (217 terms), κ, Ĥ3 (2,837) nonnegative; Fourier–Motzkin expansion and G_v W1 identity | `coefwise`, `identities` | q |
| Thm B.6: r Hurwitz on R0 (Δ3(r) 3,849 terms; Δ5(r) chart image 1,373,219 terms) | `coefwise`, `r-hurwitz` (+ `charts-ctl`, f) | q |
| Thm B.6: Y > 0 (537,756 + 478,119 image terms) | `Y-A`, `Y-B` | q |
| *(not used since version 1.1)* N = ℓ1² D(t_δ) = r1 Res_x(D, Δo) | `identities` | q |
| Sec. B.4: ℓ̂1 has 1,107 terms (ℓ1 = (c0+c2) ℓ̂1 has 2,156), none negative | `R2R-face` | q |
| *(not used since version 1.1)* N < 0 on the face F0 (1,378,542 terms; planted error 1,808 positive terms) *(evidence for the interior)* | `R2R-face` | q |
| Lemma B.5 (second root of A): D3^2-4D1D5, (b) and (c) of (10), D1, D2, D3, l1, r1r2-r3 have no negative coefficient | — *(not in this package: `../supplementary/checks/second-root`, about a minute)* | — |
| App. D item 3: exact points of R0^R with P_δ < 0 and δ2 < α2, 10 near-tight points | `witness` *(evidence)* | q |
| App. D item 3: the chart piece of c0-degree 4 (case B) keeps 22,176 negative coefficients and is negative at an exact chart point; the Lehmer-mean tests fail for p ≤ 30 at the sharpest point | — *(evidence; not wired into an item)* | — |
| Lemma B.7 (affb): D_k = b D̂_k, affinity in b, z0 independent of b and c2; (a): certificate with two gates (17, 735; σ0 412,093) and the coefficientwise facts | `window-R` | q |
| Prop. B.8 (faceR): Q3, U on c2 = 0 (S0 469,836 and 955,786 terms) | `O3-Q3`, `O3-U2p` | q |
| Prop. B.8: W1, W3, W4 on the face ((OC2)) | — *(open condition)* | — |
| Prop. B.9 (transR): end certificate (78 multiplier terms, σ0 81,180) | `window-R` | q |
| Prop. B.9: interior, leaf (III): Qh4 = R1_1, Qh0 = Ĥ3·N3, the coefficient facts of the convexity argument; N3 on V3 ≥ 0 (S0 78,625 terms); Qh3, Qh2, Qh1 on T1 ≥ 0 (S0 40,293, 487,562 and 6,426,951 terms); mod-p identities | `leaf3-facts`, `leaf3-N3`, `leaf3-Qh3`, `leaf3-Qh2` (q), `leaf3-Qh1` (f) | q / f |
| Thm B.10: Δ3(r) (115,321 terms) | `coefwise` | q |
| Thm B.10: Δ5(r) > 0 on {r6 > 0} (11,979,168 image terms) | `r-hurwitz-R` (f); pipeline smoke test `r-hurwitz-R-smoke` (q) | f |
| Thm B.10: Y > 0 | `Y-R` (one of the three certificates of the text; the other two are not packaged) | f |
| Thm B.10 (R1): E·Z0, E·K1, E·W_ζ (4.6, 1.9, 26.4 billion terms after expansion) | `33bR-Z0`, `33bR-Kc`, `33bR-Wz`; pipeline smoke `dfcr-smoke` (q) | f |
| Thm B.10 (R1): E·K2 ((OC1)) | — *(open condition)* | — |
| Thm B.10 (R2): brackets 2,618, 57,931, 2,618 terms | `R3-R` (= `coefwise`) | q |
| Thm B.10 (R3) (67,500 terms in binding-flux variables) | `33bR-R4` (f), **not yet run (estimate only)** | f |

### Appendix C (charts)

| statement | check | mode |
|---|---|---|
| Lemma C.1: charts A and B of R0 (and the r6 > 0 and D6 > 0 charts) are bijections with positive denominators: denominators carried through the later steps have no negative coefficient, E and r6 through the chain have none, ψ∘φ = id and φ∘ψ = id, the onto-identities (incl. Φ11 > 0), random exact samples | `chart-den` | q |

### Appendix D (sufficient conditions that fail)

| statement | check | mode |
|---|---|---|
| item 1 (LP margin −328) | — *(floating-point LP infeasibility)* | — |
| item 2 (H2b point in DFC), item 4 (W_Q point), item 5 points (a)–(c) | — *(exact points in the repository; not wired into an item; evidence)* | — |
| item 3 | `witness` *(evidence)* | q |
| item 5 identities | `identities` | q |

### Appendix H (Table 7) — controls stated there

Planted controls of every item above are run by `verify_all.py` (see the table it prints).  The undetected weak
mutants of the face certificates (1 % multiplier, −1 at the largest monomial) are documented in Table 7; they are not
run as controls.

## Paper II

| statement | check | mode |
|---|---|---|
| Thm 3.1 (scarce enzymes): written proof | — *(written proof)* | — |
| Prop. 3.7: μ0 = 49/498906526396; fold class 2.27·10⁻¹⁰ (closed form) | `scarce-mu0` | q |
| Prop. 3.7: certificate ε* = 3·10⁻⁶ (second order, 1303 boxes); controls 1.2μ*, 2μ* | `scarce` | q |
| Prop. 3.7: first-order certificate 7·10⁻⁸; fold-shaped class | `scarce-more`, `scarce-fold` | f |
| Prop. 3.7: independent multiprecision computation at 2μ* | — *(evidence; `checks/scarce/indep_mu.py` is included but not wired into an item)* | — |
| Thm 3.8, Lemmas 3.9, 4.1: written proofs | — | — |
| Thm 4.3 (layer): segment [17/2, 9] + single classes, tiling of all 24 segments | `layer` | q |
| Thm 4.3: all 24 segments, single and census classes (margins η of the twelve segments of family (i)); 12 segments by a second (compact) verifier; 13 mutations | `layer-all`, `layer-compact` | f |
| Thm 4.3, remark: exact steady-state counts at u = 0, 6, 7, 15/2, 8, 17/2, 43/5, 87/10, 9, 31/2 (3 at 7 … 43/5, 1 at the others) | `nonosc-counts` (all ten; also u = 7, 8, 17/2, 9, 31/2 inside `relax`) | q |
| Thm 4.3, controls: the exact step fails for the oscillating MpE system; independent pipeline at u = 8 | — *(certificate search; not reproduced)* | — |
| Prop. 4.4 (landing): fold values (degree-11 factor), counts 1, 3, 1, multiplicity two, u_s = 16 − 6√2; independent derivation | `slowflow` | q |
| Sec. 5 (C1) | `layer`, `layer-all` | q / f |
| Sec. 5 (C2), (C3): arcs, full equilibria u_L, u_M, u_H, w at the folds, MppF data | `slowflow` | q |
| Thm 5.1, Lemmas 5.2–5.5: written proofs | — | — |
| Sec. 5, floating-point runs at ε = 1/100, 1/10, 1 | — *(evidence)* | — |
| Sec. 6: saddles with λ1 + λ2 > 0 (rigorous root isolation); numerical searches; obstructions | — *(not packaged; evidence for the obstructions)* | — |
| Figure 1 | — *(double precision; captions say which marks are certified)* | — |

## Paper III (general theory)

| statement | check | mode |
|---|---|---|
| Thm 28 (published constants): class Jacobian of BIOMD0000000026 in the chart M = m f² (free m, e = MAPKK, f = MKP3), H1..H7 with only positive coefficients (6/39/175/557/1,257/2,368/3,808 terms) | `gt-markevich` (three implementations; one also proves the chart complete) | q |
| Thm 28, rebinding on-rate h₋6 symbolic: H1..H7 positive in (m, e, f, h₋6), H7 22,659 terms | `gt-markevich-sym` | q |
| Prop. 29: for M_MKP3, Mp_MAPKK, Mp_MKP3 all coefficients and H1..H7 of the clamped polynomial positive (two implementations, equal term counts; not for Mp_MKP3_dep) | `gt-markevich` | q |
| Prop. 29, remark: exact witness with a decoy on M_MKP3 (simple pair, rest stable, transversal) | — *(stored witness, not wired into an item)* | — |
| Prop. 17: 3-species network: conservation law, only siphon {S0,S1,S2}, exactly three positive steady states in the class (stable, saddle, stable), r0 < 0 for every species, no decoy fires at any frequency (two exact decisions) | `gt-cex` | q |
| Prop. 17: regularity (diagonal coefficients c_S negative on steady-state fluxes) | — *(written proof)* | — |
| Ex. 16(iii) (rank-two switch) | — *(stored data `rank2_switch_S2.json`, not wired into an item)* | — |
| After Prop. 21: rank-three autocatalytic example, cubic pair, quartic pair | — *(stored examples, not wired into an item)* | — |
| Prop. 26: one-site cycles OSC, OSC_R: K1 < 0 coefficientwise for S0, S1 and the complexes (24 / 174 terms), G1 > 0 for E, F (17 / 153) (two implementations) | `gt-onesite` | q |
| Example 25 (= I Example 2.5) | `BT` | q |
| Remark 27: 14-species cascade, exact Hurwitz crossing on a rational bracket (a9 > 0, Δ1..Δ7 > 0, Δ8 one simple root) | `gt-cascade` | q |
| Remark 27: unbinding at 10⁻³ of the catalytic flux removes the crossing; bound fractions | — *(in the repository; the bound fractions are printed by `gt-cascade`)* | — |
| Sec. 8/10: at certified Hopf points of the 3-site (irreversible) and 4-site (reversible) cycles no decoy on any of the nine species of the 2-site core fires (exact, two points) | `gt-threesite` | q |
| Sec. 10, three-site cycle: at the exact saddle where the double-zero route fails for every species, decoys on E and M1F give transversal pairs with the rest stable, forced by Thm 5 (M1E gives a pair with a positive real root; nothing else fires) (two implementations) | `gt-threesite` | q |
| Sec. 10, three-site cycle: 99 of 100 sampled saddles | — *(random survey, evidence)* | — |
| Sec. 10, published switches: 8 models, 35 firing pairs, 34 forced (extra: BIOMD0000000046 coIII), all transversal with the rest stable; bound fraction 9.11 %–96.73 %, median 67.10 % (two implementations) | `gt-census` | q |
| After Thm 5: 0 violations in 174,745 exact random (state, X) pairs *(evidence)* | `gt-random` (1,956 pairs), `gt-random-full` (174,745) | q / f |
| Sec. 10 (design), Hopf points at slightly different totals; Lyapunov coefficients | — *(the certified version is I Prop. 3.8: `design`, `lyapunov`)* | — |
| Sec. 10.1–10.2, supplement S1: design searches, "no design found" | — *(numerical optimisation and grid sampling, evidence)* | — |
| Sec. 10.3 (hysteresis shifts), Table 1 | — *(numerical continuation, evidence)* | — |

## Paper IV (n-site threshold)

| statement | check | mode |
|---|---|---|
| Thm 1: C₃^∅ rebuilt from the reaction list on the rational family t = 1/x_M0; on [19616607103/5·10¹¹, 39233214207/10¹²] exact Sturm counts give a9 > 0 and Δ1..Δ7 > 0, Δ8 has exactly one simple root t* with a sign change; Liu's criterion | `ns-base` | q |
| Thm 1: l1 by Kuznetsov's formula in 1200-bit balls on a ball containing t*, [−0.5649194972568… ± 6·10⁻⁵⁹] (q_M1 = 1) | `ns-base` | q |
| Thm 1: Lean kernel check of both bracket endpoints (steady state, laws, characteristic polynomial, positivity of the coefficients and Δ1..Δ7, opposite signs of Δ8), no axioms; forged inputs refused | `ns-lean` | f |
| Thm 1: independent 90-digit recomputation of l1; simulation | — *(not packaged; evidence)* | — |
| Table of explicit instances (six rows, n = 3, 4, all binding types): crossings and l1 < 0, equal to the stored certificates; four rows in Lean | `ns-base` (q), `ns-lean` (f) | q / f |
| n = 1 exclusion: a1, a2, a3 and H2 = a1a2 − a3 with only positive coefficients for all four patterns (42, 102, 102, 234 terms) | `ns-base` | q |
| n = 2 exclusion | I Thm 2.1: `nohopf`, `nohopf-impl2`, `lean` | q / f |
| Thms 2, 3, Cor. 4 | — *(written proofs)* | — |

## What a rerun does not show

The arguments that turn these computations into theorems are in the papers.  Lean covers only the parts listed under
`lean`.  Items marked *(evidence)* check finitely many points and are not used in proofs.
