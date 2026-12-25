# earlier study `no-hopf-reversible-certificate`: NINE_R without Vassena's computer certificate

**Independently checked in `no-hopf-reversible-certificate` ; check `no-hopf-reversible-certificate` replacement text applied .**
Vassena's paper (arXiv 2608.27081) was read as text (pdftotext) for the definitions of T, B2+, (MA1), (MA2), his
coordinates (5.7), Lemma 5.3, Prop. 5.4 and Prop. 5.6. None of his code was run. Nothing was sent to anyone.
status: D = computed (exact), C = written argument (here: reviewed by check `no-hopf-reversible-certificate`, awaiting human review).

## Bottom line

**PROVED independently (computed computation, reproduced by check `no-hopf-reversible-certificate`, plus a written proof argument reviewed by check `no-hopf-reversible-certificate`).** On the whole
positive steady-state set of NINE_R (the sequential distributive dual futile cycle with reversible binding), every
input of Vassena's Lemma 4.4 / Lemma 5.7 argument is positive by exact expansion in our own coordinates. That
includes T (his (4.10)), which he certifies with MATLAB (Prop. 5.4), and Delta4, which he certifies with a second
script (Prop. 5.6). So no positive steady state of NINE_R has a nonzero purely imaginary eigenvalue pair, and NINE_R
has no Hopf bifurcation. Of Vassena's paper, the proof uses only his generic identities, which we re-checked
symbolically. It does not use his certificates.

Independently reproduced by check `no-hopf-reversible-certificate`. check `no-hopf-reversible-certificate` used its own reaction-list model, its own reduced 6x6
characteristic polynomial and its own slicing (in s), and formed R = 2T - S in full: 0 negative coefficients.

- **T**: 79,847,380 terms, **666 negative**. All 666 are cancelled by 666 two-term AM-GM squares
 k x^w (x^dp - x^dm)^2 (`nhr_cert.json`, 146 KB). In 606 of the 666 rows the square is (b4 - b10)^2. So
 2T = R + sum_j k_j x^{w_j} (x^{dp_j} - x^{dm_j})^2, where R has only nonnegative integer coefficients and a positive
 term free of R1..R4. Hence T > 0.
- **Delta4**: 3,961,080 terms, **none negative**. We need no regrouping (Vassena's Prop. 5.6 regroups using (5.14)).
- Also all-positive: Delta2 (1,266 terms), Delta3 (88,721), B2+ (1,851,346), N6P5 - N5P6 (4,812), P5 (372), P6 (58),
 N5 (4), N6 (24), c1..c4.
- The same computation covers NINE (R1 = .. = R4 = 0). There T has 851,372 terms, matching 's check `irreversible-imaginary-eigenvalue` count.
 It also covers every mixed network in which any subset of the four binding steps is irreversible. See Scope.
- Decisive check: `python3 -I nhr_verify.py`, 63 s wall, peak RSS 2.4 GB, **exit 0** (log `nhr_verify.log`).

## Coordinates (our own, not Vassena's)

These are Vassena's 16 partial-derivative symbols p from his (5.1): a = k1[E], e1 = k1[A], u2 = k2, u3 = k3,
b4 = k4[E], e4 = k4[B], v5, v6, c = k7[F], f7 = k7[C], x8, x9, b10 = k10[F], f10 = k10[B], y11, y12.
We derived the steady-state constraints ourselves by eliminating the concentrations. They agree with his printed
(MA1) and (MA2):

 (MA1) u3 e1 b4 (y11 + y12) = y12 e4 b10 (u2 + u3)
 (MA2) v6 f10 b4 (x8 + x9) = x9 f7 b10 (v5 + v6)

Polynomial parametrization with positive coefficients (14 variables a, b4, b10, c, s, r, u3, v6, x9, y12, R1..R4):

 u2 = R1 u3, v5 = R2 v6, x8 = R3 x9, y11 = R4 y12,
 e1 = b10 (1+R1) s, e4 = b4 (1+R4) s, f10 = b10 (1+R2) r, f7 = b4 (1+R3) r.

This is a bijection from {all 14 variables > 0} onto the positive (MA1)-(MA2) set. The inverse is
R1 = u2/u3, R2 = v5/v6, R3 = x8/x9, R4 = y11/y12, s = e1/(b10(1+R1)), r = f10/(b10(1+R2)), and (MA1), (MA2) then give
e4 and f7. Note R_i = 1/xi_i or 1/eta_i in Vassena's (5.3). His coordinates divide by the reverse rates. Ours are
polynomial and extend to R_i = 0, which is NINE's face; there they reduce to check `irreversible-imaginary-eigenvalue`'s e1 = b10 s, e4 = b4 s, f7 = b4 r,
f10 = b10 r. Vassena's own expansion in his coordinates is not coefficientwise positive (he needs the E, E^sigma
argument). In ours, T is positive apart from 666 terms.

## Argument (written proof, reviewed by check `no-hopf-reversible-certificate`)

Take a positive steady state of NINE_R, with any positive rate constants. Let g(lam) = sum c_k lam^(6-k) (c0 = 1) be
the reduced characteristic polynomial (the 9x9 characteristic polynomial is lam^3 g). Split c5 = P5 - N5 and
c6 = P6 - N6 into positive and negative monomial parts in p, as Vassena does. Then:

1. Delta2, Delta3, Delta4, B2+, N6P5 - N5P6, P6, N5 > 0. Each is a nonzero polynomial with nonnegative coefficients
 in positive variables, and each has a term free of R1..R4 (D, `nhr_verify.py`).
2. T > 0 by the certificate (D).
3. Suppose there were an imaginary pair +-i w with w > 0. Then Delta5 = 0 (Orlando). (Only this direction is used. Delta5 = 0 does not imply
 an imaginary pair; for example, real roots +-1 also give Delta5 = 0.) By (4.5),
 0 = (c5 Delta2 - c1^2 c6) Delta4 - c6 Delta3^2. With the root relation Delta3 w^2 = c5 Delta2 - c1^2 c6
 (Lemma 5.7's algebra, re-checked in `nhr_verify.py`), this gives c6 = Delta4 w^2 / Delta3 > 0.
4. Identity (4.11), P6 Delta5 = (N6P5 - N5P6) Delta4 + c6 (T + N5 B2+), holds as a polynomial identity for any
 c0..c4, P5, N5, P6, N6 (re-checked symbolically in `nhr_verify.py`, c0 free). Its right side is > 0 by 1-3, so
 Delta5 > 0. This contradicts step 3. Only U = T + N5 B2+ = P5 Delta4 - P6 B1+ > 0 is needed. T > 0 with B2+ >= 0
 is our route. U alone also has 666 negative terms (check `no-hopf-reversible-certificate`), so the certificate is still needed.

So there is no nonzero purely imaginary eigenvalue at any positive steady state, and in particular no Hopf
bifurcation, degenerate or not. This is the same logical skeleton as Vassena's Thm 5.8 and as 's NINE
proof, with both certificate inputs replaced by our own exact expansions.

## Scope

The parametrization and every positivity statement hold for R_i >= 0, where the strict positivity comes from terms
free of R1..R4. Every derivation step (MA1, MA2, (4.11), Lemma 5.7) holds with some reverse binding rates equal to 0.
So the conclusion covers all 2^4 = 16 networks between NINE and NINE_R, each binding step reversible or not.
Vassena's Thm 5.8 assumes all 12 rate constants > 0. The 15 networks with at least one irreversible binding step lie
outside his statement. Absence of imaginary eigenvalues does not pass to limits, so these faces need their own proof,
which the R_i = 0 extension of our chart gives.
Not covered: boundary steady states, periodic orbits not born in a Hopf bifurcation, other kinetics.

## Strategies (as tasked)

| strategy | result | time |
|---|---|---|
| (i) expand T on the steady-state set: own polynomial chart (above) | 79,847,380 terms, 666 negative (`nhr_T.py`, full product, 46 s, 5.3 GB) | ~15 min incl. coding |
| (ii) cover the negatives by positive terms | 2-term AM-GM midpoint pairs m = (m1+m2)/2 found for all 666 (1 to 33 candidate pairs each, deltas of support <= 3). A greedy split with al = be = k/2 succeeded, with no LP needed. Positive monomials used: 1,276, leftover capacity >= 2 on each | 2 min |
| (iii) reproduce Sigma+ in Vassena's coordinates | **not attempted**. Not needed once (ii) succeeded. His expansion is not coefficientwise positive by his own account | n/a |
| other parametrizations (flux / t-family) | not tried; not needed | n/a |
| Delta4 (Vassena's Prop. 5.6) | all-positive in our chart (3,961,080 terms), no regrouping | in `nhr_verify.py` |

## Cross-checks (computed)

- `nhr_num.py 300` (log `nhr_num.log`, 9 min, exit 0): 300 random positive steady states built from concentrations
 and rate constants in exact rationals. About a third of them have 1 to 4 reverse binding rates set to 0 (mixed and
 NINE faces). Checked at each: ODE residual exactly 0; the recovered (R, s, r) reproduce the dependent entries e4
 and f7 exactly; c0..c6 from an independent sympy Berkowitz characteristic polynomial of the exact Jacobian equal the
 parametrized polynomials exactly; T, Delta2..Delta4, B2+ > 0. 203 of the states have c6 > 0, and all of those have
 Delta5 > 0. In random sampling the minimum of T/(P5 Delta4) was
 0.85. This is not a margin: an adversarial search (check `no-hopf-reversible-certificate`) reaches T/(P5 Delta4) = 2e-6, and non-real eigenvalue
 pairs with Re/|lam| = -2e-6, at parameters 10^+-6. The inequality is tight at infinity, so only the exact
 certificate settles it.
- The full (unsliced) expansion `nhr_T.py` and the sliced one in `nhr_verify.py` agree: 79,847,380 terms, 666 negative.
- At R = 0, T has 851,372 terms, equal to 's `checks/irreversible-imaginary-eigenvalue/check` `irreversible-positivity` NINE expansion.
- The characteristic polynomial in p reproduces check `irreversible-imaginary-eigenvalue`'s term counts (c1..c6: 16, 97, 280, 394, 240 (2 negative),
 50 (9 negative)).

## Files and commands (folder `results/no-hopf-reversible-certificate/`)

| file | role | command, runtime |
|---|---|---|
| `nhr_core.py` | 9x9 Jacobian in p, Bareiss characteristic polynomial (python-flint), chart substitution; writes `nhr_c.pkl` | `python3 -I nhr_core.py`, < 1 s |
| `nhr_build.py`, `nhr_T.py` | full T expansion and negative count (needs about 5.5 GB free) | `python3 -I nhr_T.py`, ~50 s |
| `nhr_neg.py` | negatives of T and midpoint partner pairs; writes `nhr_neg.pkl` (5 MB, not committed) | ~70 s, ~5 GB |
| `nhr_alloc.py` | exact greedy allocation; writes `nhr_cert.json` | < 1 s |
| **`nhr_verify.py`** | **decisive check**: re-checks the generic identities (sympy), every positivity input, and T sliced in b4 against `nhr_cert.json`. Exit 0 = pass | `python3 -I nhr_verify.py`, 63 s, 2.4 GB |
| `nhr_num.py` | exact random-state cross-check | `python3 -I nhr_num.py 300`, ~9 min |
| `nhr_cert.json` | certificate: vars, 666 rows {k, w, dp, dm, neg_monomial} | |

Needs python-flint 0.9 (`pip install python-flint`) and sympy. `*.pkl` are gitignored; rebuild them with the
commands above.

**For a later Lean check:** `nhr_cert.json` gives S compactly. R = 2T - S, however, has about 80 million terms, so a
kernel check still has to expand T itself (or check the identity at enough points or via a structured factorization).
That is the bottleneck, not the certificate. An option: check positivity slice by slice in b4 (10 slices, at most
16.5 M terms each), or find a coarser grouping of T before expanding. Not attempted.

## Caveats

- Reviewed by check `no-hopf-reversible-certificate` (checks/no-hopf-reversible-certificate): all claims hold; gaps G1, G2 fixed in wording above; G3 (no margin)
 stated in Cross-checks. written proof for the theorem once a human accepts the review; not Lean.
- (4.11), (4.5), the Hurwitz expansions, the Lemma 5.7 root relation (Delta3 w^2 = c5 Delta2 - c1^2 c6) and
 Orlando's Delta5 = 0 at an imaginary root are all re-checked symbolically at the top of `nhr_verify.py`.
- The identity is checked generically in c and P/N symbols. That it applies uses only c5 = P5 - N5 and c6 = P6 - N6,
 which `nhr_verify.py` checks are Vassena's splits in p.
- No novelty claim. Vassena states the NINE_R result (unrefereed). What this study adds is a check that does not use
 his MATLAB certificates, in a chart that also covers NINE and the mixed networks.
