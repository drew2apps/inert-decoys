# Independent checks for `studies/open-problems`

Exact re-implementations, written separately from the study's own scripts. Run them from this folder with `python3 -I <script>`.

| script | what it checks |
|---|---|
| `sym_check.py` | the rank-one update with X in two conservation laws, the D₂ identity, the elimination of D₃, the fold identity and the cubic Orlando identity |
| `defreg_search.py`, `defreg_example.py` | an exact polynomial pair that meets Definition `def:regular` along the ray and still fires |
| `azero_example.py` | the exact mass-action network with J_XX = 0 that fires at a saddle with r₀ < 0 (ω² = 1/2000, checked on the full extended Jacobian) |
| `azero_hunt.py`, `azero_search.py`, `azero_b.py`, `azero_ratio.py`, `azero_global.py` | the search for J_XX = 0 networks, the b + A² < 0 condition, and global sampling of Δ₂ |
| `net_test.py` | stress test on random rank-three conservative mass-action networks (`run_s2.json` and `run_s3.json` hold the outputs for seeds 2 and 3) |

`az13.json`, `az14.json` and `hunt31.txt` are stored outputs.
