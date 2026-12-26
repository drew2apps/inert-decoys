# What each result rests on

Kinds of support: **proof** (written argument in the paper), **exact** (integer or rational arithmetic), **ball**
(rigorous interval or ball arithmetic), **Lean** (kernel-checked, no axioms), **numerical** (floating point; evidence
only). None of the papers has been peer reviewed.

| result | support | to be trusted |
|---|---|---|
| 1: index theorem, quadrant criterion, regular switches (Thms 5, 12) | proof | the written argument |
| 1: relaxation cycles (Thm 24) | proof, using Fenichel theory and Krupa-Szmolyan / Wechselberger | hypotheses (G1)-(G6), of which (G6) must be checked case by case |
| 1: Markevich model has no Hopf bifurcation at its published constants (Thm 28) | exact, two or more implementations | the model as in BIOMD0000000026 |
| 2: decoy-free cycle has no Hopf bifurcation, all sixteen variants (Thm 2.1) | proof and exact; Lean for irreversible binding, in part for reversible | the Hurwitz criterion as written |
| 2: ME, MppF never fire (Thm 4.4) | proof and exact | the reversible case is a 65 core-hour expansion, not in the quick set |
| 2: M, Mpp never fire at stable states, irreversible binding | proof and exact | the written reduction |
| 2: the case D6 > 0 of the next line (Prop. 4.5, reversible binding) | exact; about 25 core-hours, not in the quick set | 1,688 of 84,676 slices use a positive expansion of 2.8 billion terms that one implementation computed in full and a second only on test slices |
| 2: the same, reversible binding (Thm 4.10) | **conditional** on (OC1) and (OC2) | two inequalities that are not certified; Lemma B.5 is a written argument that no one outside the project has read |
| 2: relaxation cycles at explicit constants (Thm 3.5); one orbit enclosed at binding rate 1/100 (Thm 3.7) | proof, exact, ball | the ball-arithmetic library Arb |
| 2: Hopf points at stable states (Prop. 3.3) | exact; 21 of 29 also Lean | existence only; the decoy holds 92.5 % or more of its target |
| 3: no periodic orbits for scarce enzymes (Thms 3.1, 3.8) | proof | the threshold is explicit but tiny without decoys, not explicit with them |
| 3: sharper threshold (Prop. 3.7) | ball | outward-rounded floating-point intervals |
| 3: gradient-like classes at one set of constants (Thm 4.3) | exact sums of squares | valid for those constants only |
| 4: three-site Hopf point, irreversible binding (Thm 1) | exact and ball; Lean at the bracket endpoints only | Liu's criterion and the Lyapunov coefficient are not in Lean |
| 4: every n >= 3, every binding pattern (Cor. 4) | proof from Thm 1 | the reversible threshold is due to Mislan |
| surveys, figures, design searches, hysteresis table | numerical | not used in any proof |

Items never run: `Km1-impl2` (a second implementation) and `33bR-R4`.
