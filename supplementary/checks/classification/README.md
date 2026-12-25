# Independent checks for `studies/classification`

Exact and high-precision re-implementations, written separately from the study's own scripts. Run from this folder
with `python3 <script>` (the scripts import `exact_tools.py` from the same folder).

| script | checks | typical runtime |
|---|---|---|
| `exact_tools.py` | library: exact Re/Im of p·conj(r) in u = ω², sign-cell sampling, Routh counts | – |
| `check_A1_A3.py seed` | complex-clamping identity and bijection onto the half-disk; rank-one criterion; rank-two explicit criterion against an exact decision | ~1 min |
| `check_A2_dfc.py` | slit lemma on the dual futile cycle, exact (output of seed 11 in `A2_dfc_seed11.txt`: 5,400 pairs, 0 violations) | minutes |
| `dfc_cex_check.py` | the dual-futile-cycle counterexample (`dfc_counterexample.json`): 11-species extended Jacobian at 50 digits, spectrum with ±0.828050083655 i and a positive real eigenvalue | seconds |
| `dfc_verify.py dfc_r0neg_1.json` | exact firing decision at the saddle with r0 < 0 found by `dfc_r0neg_search.py` | seconds |
| `poly_level.py`, `poly_level2.py`, `poly_opt.py`, `verify_poly4b.py` | polynomial-level evidence for the rank-three open question and the exact degree-four example | minutes |
| `relax_B.py`, `relax_B2.py`, `T0_check.py` | critical manifold, folds, slow flow, singular period T0 = 82.518 | ~1 min |
| `jumps_B.py` | fast fibres from both folds | seconds |
| `sim_B.py` | full-system simulation, period × ε for ε down to 3·10⁻⁵ | long for small ε |
| `S_points.json` | branch points with fast spectra | – |
