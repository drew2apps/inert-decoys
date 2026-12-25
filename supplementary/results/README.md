# Results

One folder per result in the paper. Each has its own notes (`REPORT.md`, `THEOREM.md` or `NOTES.md`), the scripts
that produce and check it, certificates, and Lean files where applicable. `CLAIMS.md` at the top level gives the
status of each claim. Independent re-implementations are in `../checks/` under the same folder names.

| folder | result |
|---|---|
| `no-hopf-irreversible-lean/` | dual futile cycle with irreversible binding: no Hopf bifurcation; Lean certificate |
| `no-hopf-reversible-certificate/` | all 16 binding-reversibility variants: no Hopf bifurcation; exact certificate (`nhr_verify.py`) |
| `no-hopf-reversible-lean-partial/` | reversible case in Lean: characteristic polynomial and the smaller determinants; cost model for the rest |
| `decoy-criterion/` | rank-one formula for one inert binder, quadrant criterion, Theorem D, 14 exact Hopf witnesses |
| `sign-lemmas-and-witnesses/` | fold and sign lemmas in Lean, witnesses with stability and transversality, Bogdanov-Takens point, other networks |
| `stable-core-firing/` | decoys firing at stable core states; exact decision procedure; the one-site cycle never fires |
| `frequency-exclusions/` | clamped fold lemma; low- and high-frequency exclusions |
| `index-theorem/` | index theorem for any network, regular switches, three-species counterexample, census switches, Markevich |
| `markevich-no-hopf/` | Markevich 2004 MAPK model: exact no-Hopf at published constants, rebinding knockout |
| `markevich-rebinding/` | Markevich model: rebinding Kd windows and controls (computation) |
| `dead-end-criterion/` | one added dead-end complex: imaginary-axis crossing criterion |
| `inert-binder-certified-hopf/` | interval-certified Hopf points for decoys on the dual futile cycle and the three-site cycle |
