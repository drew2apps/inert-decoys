# Regularity criterion, appendix identities and slow-binder simulations

Scripts that check statements in the paper's sections on regularity, the comparison with oscillatory-core
criteria, the Hopf curve from the double zero, the appendix proofs and the slow-binder limit.
All run with `python3 -I <script>` from this folder.

| Script | Checks | Time |
|---|---|---|
| `hurwitz_fold.py` | identities behind the Hurwitz regularity criterion (symbolic) | seconds |
| `appendix_identities.py` | identities used in the appendix proofs (fast-binder bound; Hurwitz step for the reversible cycle) | seconds |
| `flux_trace.py` | the three-species counterexample is regular (negative diagonal at every steady state) | seconds |
| `faces_A5.py` | fold lemma on all 16 reversible/irreversible variants of the dual futile cycle (exact) | ~12 s |
| `rank1_example.py`, `rank2_witness.py` | rank-one switches; the rank-two switch S2 and its exact decoy witnesses | seconds |
| `bt_kernel.py` | the double zero at the explicit example is a Jordan block (exact) | seconds |
| `nine_example.py` | numbers for the worked comparison example | seconds |
| `gsp_sim.py` | slow-binder simulations (period x epsilon), output `gsp_sim.json` | ~10 min |
| `search_rank2.py`, `rank2_example.py`, `cex_regularity.py`, `search/` | searches that found the examples (not needed to check them) | varies |
