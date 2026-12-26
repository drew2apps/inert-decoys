# The case D6 > 0 for reversible binding (Proposition 4.5 of paper 2)

Claim: `Delta5(r + t*lambda*D) > 0` for all positive states of DFC_R with `D6 > 0` and all `t >= 0` (decoy on M).

`g` is D6 without its positive factor in the flux variables. With `hMpp = hE + tau` (`tau > 0`, folder `T`) or
`hE = hMpp + sig` (`sig >= 0`, folder `S`), Delta5 splits into 42,338 slices by its exponents in `t, a, b, u1..u4`. For each
slice P one of these is recorded:

| record | T | S |
|---|---|---|
| no negative coefficient | 11,595 | 11,920 |
| `P = s0 + s1*g`, with s0, s1 coefficientwise nonnegative | 29,046 | 25,916 |
| `L*P = s0 + s1*g`, with L of degree 1 | 9 | 0 |
| image of P on a rational chart has no negative coefficient | 1,688 (chart P1b) | 4,502 (chart P1a) |

Chart P1a is all of the region of `S`. Chart P1b is only the part `e < 0` of the region of `T`; on the rest (chart P2) the whole of
Delta5 has a chart image with no negative coefficient: 876 slices, 2,793,067,264 terms (folder `p2`). One implementation computed
that image in full (`p2/chart_sliced.py`); the second (`p2/slice2.py`) was run on test slices only.

## Recheck

The slice records (about 0.5 GB) are not in this repository. They are the files `d6-gated-T.tar` and `d6-gated-S.tar` of the Zenodo
record 10.5281/zenodo.25618084. Unpack both, then, with Python 3, `python-flint` and `sympy`:

```
python3 -I cert/combine.py d6-gated-T                       # counts, and the sum of the slices at 6 rational points
SHARD=0/400 python3 -I cert/verify2.py d6-gated-T           # rechecks shard 0 of 400: about 100 slices, a few minutes
```

`cert/verify2.py` shares no code with the search: from the network data in
`DFC_R_M.json` it rebuilds each slice and rechecks its certificate exactly. All
shards together take about 16 core-hours for `T` and 11 for `S`; each writes `verify_i_n.json` into the folder, and
`combine.py` reads those files, so remove the `verify_*.json` of the original run before a new full run. `cert/worker.py` (with `cert.py`, `gslicer.py`, `d5slices.py`,
`chartfb.py`) is the search, `cert/controls.py` the planted errors. `T/` and `S/` hold the logs of the full runs, the planted-error
logs and the lists of slices that use a chart.
