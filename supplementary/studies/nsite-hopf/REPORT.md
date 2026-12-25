# Hopf bifurcations in the n-site sequential distributive cycle, every binding variant, n >= 3

Network `C_n^R`: substrate `M0..Mn`, kinase `E`, phosphatase `F`; for each site `i = 0..n-1`
`Mi + E -> MiE -> M(i+1) + E` and `M(i+1) + F -> M(i+1)F -> Mi + F`, plus the unbinding reaction `MiE -> Mi + E` or
`M(i+1)F -> M(i+1) + F` exactly for the complexes in a set `R` (the binding pattern; `R = {}` is irreversible
binding, `R = all` is the usual reversible model). Mass action, all rate constants of the reactions present are
positive. Three conservation laws (E, F and substrate totals); reduced dimension `s = 3n`.

What was known (GATE.md). For n >= 3, the existence of Hopf bifurcations in the sequential distributive cycle was
claimed for reversible binding in an unrefereed 2026 preprint (Mislan, hexagon:2610.00313), which also gives the
site-addition argument (its Theorem 4.1) and the n = 1 exclusion (its Lemma 4.5). We found no prior statement, proof
or numerical report for irreversible or mixed binding (the "strongly irreversible" network of Kaihnsa–Telek and the
faces between it and the reversible model). We give a computer-assisted proof at the fully irreversible face for
n = 3, with an exact crossing certificate and a ball-arithmetic first Lyapunov coefficient, and combine it with two
perturbation lemmas. Adding unbinding reactions is an instance of the inheritance theorem of Banaji, Boros and
Hofbauer (enlargement E1, arXiv 2312.12897 Thm 3.2). Adding a site is the regular-perturbation argument of Mislan's
Theorem 4.1, restated here so that the new site may have irreversible binding. Together they give a supercritical
Hopf bifurcation for every n >= 3 and every binding pattern. Because the reversible case follows from the
irreversible one by E1, this also gives an independent proof of the reversible statement. This is a short note:
one certified base point plus standard perturbation lemmas.

## Results

**Theorem 1 (base case, n = 3, irreversible binding; exact computation + kernel-checked endpoints).** There is a
one-parameter family of positive rate constants for `C_3^{}` along which a positive steady state crosses the
imaginary axis transversally at a parameter value `t*`, with all other eigenvalues on the class in the open left
half-plane, and first Lyapunov coefficient `l1(t*) in [-0.56491949725... +/- 1e-59]` for the eigenvector normalised
by `q_M1 = 1` (Kuznetsov's (3.20), chart with E, F, M0 eliminated); only its sign is intrinsic (ball arithmetic). Hence a supercritical Hopf bifurcation: orbitally asymptotically stable (within the class) periodic
orbits for parameters on one side of `t*`.

- Family: fixed rational steady-state fluxes and concentrations (convex parameters); the parameter is `t = 1/x_M0`
  with all fluxes fixed, so the rate constants `k_r = v_r / x^{y_r}` stay positive (only those of reactions
  consuming `M0` move, linearly in `t`).
- Crossing (`hopfcert.py`, exact): `a_9 > 0` and Hurwitz determinants `H_1..H_7 > 0` on the whole rational bracket
  `[19616607103/500000000000, 39233214207/1000000000000]` (exact Sturm root counts of their polynomials in `t`);
  `H_8` has exactly one simple root `t* = 0.0392332142065305603857...` there. Liu's criterion then gives exactly one
  imaginary pair, the rest stable, and transversality (`dH_8/dt != 0`).
- Lyapunov coefficient (`l1ball.py`): Kuznetsov eq. (3.20) with `C = 0` (all rates at most quadratic), evaluated in
  python-flint ball arithmetic at 1200 bits on a ball containing `t*`; eigenvalue enclosed by certified polynomial
  root isolation, eigenvectors by solving nonsingular square subsystems, linear solves rigorous. The ball for `t*` is
the union of the exact endpoint balls of its isolating interval (width 6e-91), so it contains `t*` by
construction. An independent recomputation (sympy + mpmath, full coordinates, bordered solve; 90-digit floats) agrees
to 40 digits.
- Lean (`lean/Hopf_3site_irreversible.lean`, core Lean, `decide +kernel`, no axioms): at both bracket endpoints the
  kernel checks the positive steady state (`N . FL = 0`, all data positive), the three conservation laws, the
  reduced characteristic polynomial (`s . det(t L1 diag XA - L2 A) = t^3 P(t)` at `m+1` points), positivity of all
  coefficients of `P` and of `H_1..H_7`, and opposite signs of `H_8`; and that the endpoints are the same family.
  Not in Lean: positivity on the interior of the bracket, simplicity of the root, Liu's theorem, the Lyapunov
  coefficient. Forged inputs refused (6), sanity flip rejected (`lean/forge.log`, `lean/flip.log`).
- Independent float check (`simcheck.py`, not a proof): on the unstable side the simulated cycle amplitude is
  0.241 at distance 0.01 and 0.485 at 0.04 (ratio 2.01, square-root law); the stable side decays.

**Theorem 2 (adding unbinding reactions; proof).** Let `C_n^R` have a nondegenerate Hopf point (simple pair
`+-i w`, the rest of the reduced spectrum in the open left half-plane, transversal in a C^1 parameter `mu`, `l1 != 0`).
For every `R' ⊇ R` there are positive unbinding constants such that `C_n^{R'}` has a nondegenerate Hopf point with
the same sign of `l1`.

Proof. Give each added unbinding reaction the rate constant `delta > 0`. No species or conservation law changes;
the vector field depends smoothly on `(mu, delta)` including `delta = 0`, where it is the old one. The steady state
is a nondegenerate zero of the field restricted to the class (no zero eigenvalue on the class), so by the implicit
function theorem it continues smoothly in `(mu, delta)`, staying positive. The simple pair continues as
`lambda(mu, delta)`; `Re lambda(mu0, 0) = 0` and `d Re lambda / d mu != 0` give `mu(delta)` with
`Re lambda = 0`, `Im lambda != 0`; the other eigenvalues stay in the open left half-plane, and `l1` and the
transversality derivative are continuous, so they keep their signs for small `delta`. ∎ An unbinding reaction is the
negative of its binding reaction, so this is the enlargement E1 of Banaji–Boros–Hofbauer (arXiv 2312.12897, Thm 3.2).

**Theorem 3 (adding a site; proof).** Let `C_n^R` have a nondegenerate Hopf point in a one-parameter family
`mu -> (k(mu), T(mu))` (rates, totals). Then for every binding pattern `R_new` of the two new complexes,
`C_{n+1}^{R ∪ R_new}` has a nondegenerate Hopf point with the same sign of `l1`.

Proof. The new species are `MnE`, `M(n+1)`, `M(n+1)F`; new reactions `Mn + E -> MnE` (constant `eps a`),
`MnE -> M(n+1) + E` (`c`), `M(n+1) + F -> M(n+1)F` (`b`), `M(n+1)F -> Mn + F` (`d`), and unbinding `MnE -> Mn + E`
(`u`), `M(n+1)F -> M(n+1) + F` (`u'`) as `R_new` prescribes; `a, b, c, d > 0`, `u, u' >= 0`; keep the old totals
`T(mu)` (the new species join the existing E, F and substrate totals; there is no new conservation law). At
`eps = 0` the point `(x(mu), 0, 0, 0)` is a steady state in the class. In the coordinates (old, new) the Jacobian
there is block upper triangular: the new equations depend on old species only through `eps a Mn E` and
`-b M(n+1) F`, whose old-species derivatives vanish at `eps = 0`, `M(n+1) = 0`. The new block, in the order
`(MnE, M(n+1), M(n+1)F)`, is `[[-(c+u), 0, 0], [c, -bF, u'], [0, bF, -(d+u')]]`, with eigenvalues `-(c+u)` and
those of a 2x2 block with trace `< 0` and determinant `bFd > 0`: all in the open left half-plane. Since the
Jacobian maps into the stoichiometric subspace and the number of conservation laws is unchanged, the spectrum on
the class is the old reduced spectrum together with these three. Hence the steady state is nondegenerate on the
class and continues by the implicit function theorem to `eps > 0`, the old coordinates staying positive. The
three new steady-state equations hold exactly: `(c+u) MnE = eps a Mn E`, `(d+u') M(n+1)F = b F M(n+1)` and
`c MnE + u' M(n+1)F = b F M(n+1)`, so `M(n+1) = c (d+u') MnE / (b F d)`; for `eps > 0` all three new coordinates are
positive, and the continued steady state is positive. The simple pair continues and the
transversality argument of Theorem 2 gives `mu(eps)`. At `eps = 0` the critical eigenvector is `(q_old, 0)`, the
quadratic terms map old directions into old components only (new equations have no old-old second derivatives at
`eps = 0`), so the solves `A^{-1} B(q, qbar)` (on the class) and `(2iw - A)^{-1} B(q, q)` have zero new parts, and
`B` of two such vectors again has zero new components. The old block row of the adjoint equation is the old adjoint
equation; the adjoint vector `p` has in general a nonzero new part, but it pairs only with vectors whose new part
vanishes, so `<p, .> = <p_old, .>` and the normalisation `<p_old, q_old> = 1` is unchanged. Hence `l1` of the
extended system at `eps = 0` equals the old `l1`, and by continuity its sign persists for small `eps > 0`. ∎
This is the argument of Mislan's Theorem 4.1 (reversible binding in the new site); the version here also allows
`u = 0` or `u' = 0`. We were unable to deduce it from the enlargements E1–E6 of Banaji–Boros–Hofbauer.

**Corollary 4 (proof from Theorems 1–3).** For every `n >= 3` and every binding pattern `R` (all `2^{2n}` of them),
`C_n^R` has positive rate constants and totals with a supercritical Hopf bifurcation, hence orbitally
asymptotically stable periodic orbits (within the stoichiometric class). Start from Theorem 1, add sites with
Theorem 3 (choosing each new pair's unbinding as `R` prescribes), then add the remaining unbinding reactions of the
first three sites with Theorem 2.

For n = 1 (all 4 patterns; direct Hurwitz computation, `n1_check.py`: the cubic's `a1, a2, a3` and
`H2 = a1 a2 - a3` have only positive coefficients in convex parameters; consistent with Mislan's Lemma 4.5 and the
global convergence of Angeli–Sontag 2008) and n = 2 (all 16 patterns; this repository's `no-hopf-*` results, not
refereed, and Vassena's preprint for reversible binding) no positive steady state has a purely imaginary eigenvalue
pair. So, conditional on the n = 2 result, three sites is the exact threshold for Hopf bifurcation for every binding
pattern.

**Explicit instances (exact crossing + ball-arithmetic `l1 < 0`; four also kernel-checked at the endpoints).**

| case (`cert_*.json`) | n | binding | t* | l1 enclosure | Lean endpoints |
|---|---|---|---|---|---|
| 3site_irreversible | 3 | none | 0.0392332142 | -0.5649194973 ± 1e-59 | yes, 18 s |
| 3site_reversible_small | 3 | all, unbinding flux 1e-6 | 0.0392329555 | -0.5649250228 ± 1e-59 | no |
| 3site_reversible_O1 | 3 | all, unbinding flux 1/100 | 0.0388610085 | -0.5726633004 ± 1e-59 | yes, 22 s |
| 3site_mixed_E_only | 3 | kinase complexes only, unbinding flux 1e-4 | 0.0392100760 | -0.5654293458 ± 1e-59 | no |
| 4site_irreversible | 4 | none | 0.0392332908 | -0.5649191340 ± 1e-59 | yes, 95 s |
| 4site_reversible | 4 | all, unbinding flux 1e-6 | 0.0392330321 | -0.5649246595 ± 1e-59 | yes, 120 s |

Unbinding flux 1/100 is comparable to the site fluxes (0.0016–0.081), so the reversible three-site case holds well
outside the small-unbinding regime of Theorem 2. The four-site points sit next to the three-site one (new site with
concentrations and flux `1e-6`), as Theorem 3 predicts. The `l1` values use the normalisation `q_M1 = 1`.

The Hopf point is extreme: `w = 3.56e-4` (period about 1.8e4 time units) and the kinase is 99.9% sequestered.
Existence is proved; the point is not biologically typical.

## Why two sites cannot and three can (observation, not a theorem)

At the three-site point the kinase is almost entirely held by the last site's complex: `M2E / E_tot = 0.9988`
(free E 0.019, `M2E` 86.97); the phosphatase is 86% in `M1F`. The two-site core (sites 0, 1) therefore sees the
third site as a slowly exchanging partner that sequesters its enzyme, the same structure (95–99.99% sequestration,
slow exchange) that creates imaginary pairs when one inert binder is added to the Hopf-free two-site cycle (results
`decoy-criterion`, `index-theorem`). Mislan's preprint describes the same mechanism as dynamic sequestration of the
shared enzymes. No computation here shows that the two-site core plus an inert binder reproduces the crossing; the Hurwitz sign pattern that changes between `n = 2` (all `H_k > 0` whenever `a6 > 0`)
and `n = 3` was not analysed further.

## Status summary

| Claim | Status |
|---|---|
| n >= 3 reversible binding Hopf | claimed with proof by Mislan (unrefereed); independently re-derived here via E1 |
| n >= 3 irreversible and mixed binding Hopf (all `2^{2n}` patterns), supercritical | proof (Theorem 2 = BBH E1, Theorem 3 = Mislan's site addition allowing irreversible new sites) from an exact base case |
| n = 1, all 4 patterns: no imaginary pair | exact coefficient positivity (`n1_check.py`) |
| Base case n = 3 irreversible: crossing | exact computation; endpoints kernel-checked in Lean (no axioms) |
| Base case l1 < 0 | ball arithmetic; independent 90-digit recomputation agrees; float simulation consistent |
| Six explicit instances (n = 3, 4) | exact crossing + ball-arithmetic l1; four with Lean endpoint checks |
| Third site acts as a sequestering decoy | numerical observation |

Not done: a second rigorous (ball) implementation of `l1` (the independent check is 90-digit floating point); Lean for
the interior of the bracket (Sturm sequences), Liu's criterion, and the link from the Lean `N`/`Yt` data to the
printed reaction list (checked by hand in an independent review).

## Files

`GATE.md` (prior work), `nlib.py` (networks, exact Jacobians), `hopfcert.py` (exact crossing certificate),
`l1ball.py` (ball-arithmetic `l1`), `cases.py` (six cases; `--write` writes `cert_*.json`, about 10 s),
`simcheck.py` (float simulation, about 40 s), `n1_check.py` (n = 1, under 1 s), `gen_lean.py` + `CycleHopfLib.lean` (Lean endpoint certificates),
`lean/` (generated files, build logs, forgery and flip tests), `ci.sh`.
