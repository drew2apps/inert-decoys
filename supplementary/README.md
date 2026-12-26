# Supplementary data and scripts

Data behind statements that the papers mark "not in package". `checks/d6-gated` (Prop. 4.5) and `checks/second-root` (Lemma B.5) support proofs in
paper 2; nothing else here is needed for one. These are research folders with their original notes: some scripts are exploratory, and the
notes may use older numbering
and name files (such as `CLAIMS.md`) of the private research repository that are not included. Paths are those named in the tables of the papers.

| paper | statement | where |
|---|---|---|
| 1 | saddle with r0 < 0 and an imaginary pair | `checks/classification/dfc_cex_check.py`, `dfc_counterexample.json` |
| 1 | rank-two switch, Example 16(iii) | `checks/regularity-and-appendix-identities/rank2_*` |
| 1 | rank-three and quartic examples after Prop. 21 | `checks/open-problems/azero_example.py`, `defreg_example.py`; `checks/classification/verify_poly4b.py` |
| 1 | threshold condition, Prop. 30 | `checks/threshold-identity/threshold_identity.py` |
| 1 | Markevich model with its own constants | `checks/realistic-decoys/`, `studies/realistic-decoys/` |
| 1 | random survey of the sign of ab | `studies/criticality/` |
| 1 | clamped fold lemma; 14 crossings in Lean | `results/frequency-exclusions/`, `results/sign-lemmas-and-witnesses/` |
| 1 | published switches | `results/index-theorem/`, `census/`, `data/` |
| 2 | Prop. 4.5, reversible binding (D6 > 0) | `checks/d6-gated/` (its README says how to recheck) |
| 2 | Lemma B.5 (second root of A) | `checks/second-root/check_second_root.py` (needs python-flint; about a minute) |
| 2 | Remark 4.12 (clamp certificates) | `results/frequency-exclusions/clamp_certs.*`, `verify_clamp_sympy.py` |
| 2 | Appendix D, items 2 and 4 | `checks/u-route-w/data/W_H2b_E1.json`, `checks/u-route-w/e1/W_Q.json` |
| 3 | saddles with lambda1 + lambda2 > 0 (Sec. 6) | `studies/global-obstructions/exact_obstruction.py` |

Pickled caches of intermediate polynomials are left out, so a few exploratory scripts must regenerate them. Where a
script asks for an SBML file, `checks/realistic-decoys/BIOMD0000000026.xml` (BioModels, CC0) is the one used.
