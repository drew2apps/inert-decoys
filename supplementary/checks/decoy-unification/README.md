# Independent checks for `studies/decoy-unification`

Code here shares nothing with the study's scripts; it reads only the study's numbers (copied as `input_*.json`).
Run each with `python3 -I`; each takes under 10 s on one core. Stored outputs are the `.out` files.

| script | checks |
|---|---|
| `check_identity.py` | the load identity (Schur complement) symbolically and on exact cascade instances, including `g(0) = 0` |
| `check_limit.py` | the fast-recycling limit of the downstream one-site layer's load (`alpha l/(l+beta)`) |
| `check_witness.py input_witness.json` | the 14-species cascade crossing: steady state, Hurwitz minors and Sturm counts on the bracket, spectrum at the crossing |
| `check_core.py input_witness.json` | the upstream dual futile cycle at the witness: index-one saddle with stable clamped network |
| `check_unbind.py input_witness.json` | the crossing with unbinding added to all six complexes at `theta` times the catalytic flux |
| `check_thirdsite.py input_3site_irreversible.json` (and `input_4site_reversible.json`) | exact decision that no inert decoy on any core species fires at the 2-site core state under the multisite Hopf point |
