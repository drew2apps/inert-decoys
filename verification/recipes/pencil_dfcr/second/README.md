# Second implementation of the DFC_R substituted-Delta5 slices

- `mybuild.py`, `myslice.py`: builder (Faddeev-LeVerrier over fmpq_mpoly), Leibniz expansion of the 5x5 Hurwitz
  determinant, monomial-wise region substitution and box-pruned truncated products. No code shared with build.py or
  pencil_sliced.py.
- `second_slice.py` (launcher `run_second.sh NW`, restart-safe with claim files): for each of the 876 (t,a,b)
  slices, term count, negative count, SHA-256 of the terms in the ring's canonical order, exact values at the 3
  points of pencil_sliced.py, and values mod p = 2^61 - 1 at 3 random points (seed 20261220). Output
  `second_w*.jsonl`.
- `modp_direct.py`: third, independent evaluation of all 876 slice values mod p at the same random points
  (build.py's r and D, the chart map as numbers mod p, (t,a,b) symbolic, Hurwitz determinant by cofactors). Output
  `modp_direct.json`. With slice degree about 40 and p about 2^61, a slice polynomial that differs from the true one
  agrees at one random point with probability below 40/2^61 (Schwartz-Zippel).
- `compare_second.py`: PASS iff for all 876 slices the term counts agree with the first implementation, both have
  negative 0, the 3 exact values agree, and the mod-p values equal the independent evaluation.
The first implementation's logs have no hashes; the hashes here are recorded for later comparison.

## Result (2026-12-21)
`compare_second.py` (log `compare_second.log`): **PASS**. All 876 slices agree:
- term counts equal to the first implementation, 8,134,396,274 terms in total;
- negative coefficients: 0 in both implementations;
- exact values at the 3 small points equal;
- values mod 2^61 − 1 at 3 random points equal to the independent evaluation `modp_direct.py`.

Cost: 77.5 core-hours for the expansions plus 11.5 core-hours for the point values (4 workers, about 20 h wall
clock). Peak memory 5.62 GB for one slice. The largest slice, (t,a,b) = (3,4,5), has 36,126,369 terms and took
2,180 s. Three workers were killed for lack of memory during the run (2 restarts of worker 0, 1 of worker 2).
They were restarted by `run_second.sh` and their slices were run again from the start, so every record comes
from a finished run.
