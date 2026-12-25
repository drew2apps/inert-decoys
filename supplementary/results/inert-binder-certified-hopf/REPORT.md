# earlier study `inert-binder-certified-hopf`: Hopf in the 3-site cycle (independent check) and "decoy binding" Hopf in the dual futile cycle

Independently checked in `inert-binder-certified-hopf` (checks/inert-binder-certified-hopf); check `inert-binder-certified-hopf` replacement text applied . status: A Lean, B checker, C written
proof, D computed, E quoted, W withdrawn. Nothing is claimed as new; "not found in sources read" only where said.
studies chosen: (c) n-site cycles and (a) which added complexes create oscillation. (b) and (d) not attempted.

## Bottom line
1. **3-site sequential distributive cycle has Hopf points (computed; independently certified by check `inert-binder-certified-hopf`).** earlier: exact
 rational brackets on a segment along which all rates move (Liu's conditions checked at the bracket ends only).
 check `inert-binder-certified-hopf` (`checks/inert-binder-certified-hopf/certify.py`, independent code): with all rate constants and the M and E totals fixed and F_tot
 the only parameter, an interval-Krawczyk enclosure of the unique steady state in a box over the whole bracket,
 a_s > 0 and H_1..H_{s-2} > 0 on the whole bracket, a sign change of H_{s-1}, and an enclosure of dH_{s-1}/dF_tot
 excluding 0, for 3-site irreversible (two points) and reversible (one point) binding. l1 < 0 at one irreversible and
 the reversible point (supercritical), l1 > 0 at the other irreversible point (40-digit floats). **Prior art:**
 Mislan 2026 (GitHub mmislan/palomar-p064, unrefereed, Lean statement read, proof not checked) claims, for every
 n >= 3 with reversible binding and all rate constants positive, a rate family with orbitally asymptotically stable
 periodic orbits. Our reversible n = 3 points are consistent with it and add nothing beyond an independent instance;
 the irreversible-binding case is outside his stated hypotheses.
2. **An inert binder creates a Hopf bifurcation in the Hopf-free NINE (computed, interval-certified by check `inert-binder-certified-hopf` with
 independent code).** Add a new species Z with its own total and X + Z <-> XZ (Z binds nothing else; XZ does
 nothing). For each X in {M0, M1, M2, E, F} on NINE, and for X in {E, M2} on NINE_R, check `inert-binder-certified-hopf` certified a simple
 transversal Hopf point with all rate constants and the M, E, F totals fixed and Z_tot the only parameter: the
 steady state is stable below z* and has one unstable complex pair above it (Z_tot = 0 is NINE / NINE_R, so Z is
 necessary). At 7 of the 11 certified points the class has a single positive steady state; the others have three.
 Both supercritical (l1 < 0: NINE+E.Z, F.Z, M1.Z, M2.Z; NINE_R+E.Z, M2.Z) and subcritical points occur; near
 two supercritical points simulations show a small cycle with amplitude growing like sqrt(Z_tot - z*).
 **Conditions found:** at every point found, Z holds 95-99.99% of X, the decoy exchanges slowly (speeding kon and
 koff by 10 at fixed Kd removes the instability; slowing them leaves a saddle), and catalytic constants span 4-6
 decades; constants are dimensionless and not matched to any measured system. **Mechanism:** the same as earlier's dead
 ends: on NINE the frozen-decoy limit is a saddle and the fast-exchange limit is stable, the pattern of Theorem
 D1, which appears to apply with Z treated as an inert old species (check `inert-binder-certified-hopf` reading). **Prior art:** oscillations from
 sequestering a fully phosphorylated substrate (Suwanmajo & Krishnan 2018, downstream App sequestration, numerical)
 and from a kinase store (Marrone, Sepulchre & Ventura 2023, NINE_R + K <-> K0, numerical) are known for NINE_R;
 the X = M2 and X = E cases on NINE_R are variants of these. The exact statement for NINE (irreversible binding),
 all five binding targets, was not found in sources read.
 Biological reading (hypothesis, not tested with data): a tightly binding, slowly exchanging partner that holds nearly
 all of a kinase, phosphatase or substrate form can turn the two-site cycle into an oscillator. No measured constants
 were used.
3. Pattern (computed, sampling): NINE has 0 states with 2 RHP roots in 3000 samples (consistent with the earlier no-Hopf
 proof); NINE+M0·F dead end 52/3000; 3-site 176/3000 (irr.), 58/3000 (rev.); decoys 3–17/3000 (M1·Z: complex unstable
 pairs only seen at 20000 samples). "Two sites + any one extra binding" and "three sites" both escape the no-Hopf
 structure; two sites alone do not.

## Kill tests (written before the runs) and outcomes
- K1 method must find no 2-RHP state for NINE (proved Hopf-free): passed (0/3000, `nsite.py 2 I 3000 1`), also NINE_R 0/3000.
- K2 method must find unstable complex pairs on earlier's known Hopf case NINE+M·F dead end: passed (52/3000).
- K3 every claimed bracket must have the stable signs at t=0 and H_{s-1}<0 at t=1 exactly, and Liu's conditions at both
 bracket ends: passed for all listed files; one M2·Z segment (seed 34) failed (sign change was a real pair) and one
 (seed 42) also failed — reported, replaced by seed 41 which passes.
- K4 (would kill study-X claim 2) decoy Hopf only an artefact of rationalisation: the exact steady-state parametrisation
 v = R c (integer rays), k = v / x^y makes every segment point an exact positive steady state; not triggered.

## Exact: what is and is not shown
For each bracket: at both rational ends t_lo < t_hi (width 2^-60) of the segment (x,c)(t), the characteristic
polynomial on the class (char poly of the full rational Jacobian divided by lam^(n-s), python-flint over Q) has a_s>0,
H_1..H_{s-2}>0, and H_{s-1}(t_lo)>0>H_{s-1}(t_hi). By continuity H_{s-1} vanishes inside; Liu's criterion then gives a
simple Hopf point **provided** the other conditions stay strict inside the bracket, which is not interval-certified
(hence exact computation, not B). First Lyapunov coefficients: computed by check `inert-binder-certified-hopf` (`lyap.py`, validated on Lorenz); sign varies from point to point
(see check `inert-binder-certified-hopf` table). Simulations near supercritical points (check `inert-binder-certified-hopf` `sim.py`) show sqrt-law amplitudes; earlier's own simulations
at t = 1 are far from the bifurcation and do not identify its type.

## Files
nsite.py (n-site/decoy networks, sampler), witness3.py (first exact 2-RHP check, 3-site), hopf_bracket.py (exact
brackets), hopf_*.json (witness data: species, reactions, rays, x1,c1,x2,c2, bracket), sim.py (ODE check).
Reuses `dead-end-criterion`/d1lib.py and F1_deadend_map/f1lib.py. Run: `python3 hopf_bracket.py 2 I 31 E+Z` etc. (< 2 min each).

## Next (for review / later )
Interval-certify one bracket (Krawczyk on (H_{s-1}=0) plus sign bounds), compute l1, read the palomar repo's statement
(binding reversibility, whether n=3 witness matches), decoy Hopf on NINE_R for M0/M1/M2, and test real decoys
(PEA-15 binding ERK, KSR scaffold) with measured constants. Nothing sent to anyone.
