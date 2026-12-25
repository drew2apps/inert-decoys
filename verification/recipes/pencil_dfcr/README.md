# Reversible-binding case (DFC_R): large-memory run

`run_dfcr.sh` repeats the DFC pencil proof for the reversible-binding cycle. On a 7 GB machine the
computation of Delta4 is killed for lack of memory; Delta3 is already computed there (698,511 terms, none
negative). Expected sizes: Delta4 roughly 10^7 terms, Delta5 several 10^7 terms, the substituted Delta5 several
10^8 terms (processed one t-degree slice at a time). Recommended: 64-128 GB RAM, one core suffices; python-flint
0.9, sympy. If memory is still short, split `region_sub.py` further by the exponents of variables that the
substitution does not touch (a, b, u1..u4, hMpE, hMpF, t): each group is independent.

Success criterion: every printed negative count is 0 and the random-point checks pass. Then (P') holds for
X = ME in DFC_R, hence (by the mirror symmetry ME <-> MppF) part (a) of Conjecture 33 for DFC_R.

## Result of the sliced run (2026-12-20)
`run_dfcr_sliced.sh` (via `pencil_sliced.py`) on 4 cores / 15 GB: all 876 (t, a, b)-slices of the substituted Delta5
have no negative coefficient; 8,134,396,274 terms in total (t^0: 1,009,427,859; t^5: 1,275,086,670); the slice
sums equal the independent exact Hurwitz value at all 3 test points (`combine_R_final.log`). 64.5 core-hours, peak
4.59 GB per worker. Status: computer-assisted (one implementation).

Mirror for DFC_R: ME <-> MppF needs u1 <-> u3 and u2 <-> u4 together with the DFC swap (`../mirror_R.py`: invariant
with the u-swap, not without). Combine with `python3 -I ../../combine_slices.py --expect 876 w*.log shard*.log`
(last line PASS/FAIL). Planted controls: `python3 -I planted_controls.py` (about 10 min).
