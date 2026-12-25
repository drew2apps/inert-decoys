# Independent re-implementation: realistic decoys in BIOMD0000000026

Rebuilt twice from scratch (from `data/extraction.json` in exact rational arithmetic, and from an own parse of
the SBML), cross-checked against each other, with the conserved pools found from the integer left null space.
Adds, beyond the study in `studies/realistic-decoys/`: exact rational Routh right-half-plane counts
(`exact_core.routh_rhp_count`), an exact firing decision by real-root isolation (`exact_core.firing_decision`)
run over all 1178 grid saddles (`never_all.py`), all steady states at fixed totals (`bistable.py`), effective
totals including decoy-bound protein (`eff_tot.py`), direct optimisation of kon (`push_kon.py`,
`push_percap.py`), exact Hurwitz brackets for the two purely imaginary pairs (`hopf_exact.py`), 50-digit first
Lyapunov coefficients (`lyap_mine.py`) and cycle continuation across the bifurcation (`hyst2.py`).
`NOTES.md` records the findings, including the four corrections folded into the study's report.

`ci.sh` rebuilds the model twice and recounts the steady states at four total-vectors (about 1 minute).
