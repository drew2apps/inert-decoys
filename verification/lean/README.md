# Lean kernel checks

Lean 4 core, toolchain `leanprover/lean4:v4.24.0` (pinned in every `lean-toolchain`), no Mathlib, no `sorry`, no
`native_decide`; decisions by `decide +kernel` or by kernel evaluation of exact integer encodings.  Run
`./build_lean.sh` (or `python3 -I ../verify_all.py --only lean`); it builds the projects one Lean process at a time,
compares the axiom audits with `../expected/lean/`, runs the forged-input and flipped-statement files (which must be
refused), and ends with `LEAN ALL OK`.  About 25 minutes on one core; peak memory 5.7 GB (one module of
`nohopf_dfcr_partial`), so this is part of `--full` only.

| folder | what the kernel checks | paper statement |
|---|---|---|
| `nohopf_dfc/` (lake project `ninecert`) | the reduced characteristic polynomial of DFC, built in the kernel from the 8 reactions in the chart of App. A (Rho = 0); c1, Delta2, P6, N5, N6P5 - N5P6 with positive coefficients; Delta3, Delta4, B2+ and T (851,372 terms) with nonnegative coefficients through slice-wise Kronecker encodings matched to the expansion by hashes mod 2^61 - 1; the Hurwitz determinants and identity (H5) over any ordered commutative ring | Thm nohopf for DFC |
| `nohopf_dfcr_partial/` (`ninercert`) | the reduced characteristic polynomial of DFC_R from the 12 reactions; c1..c4, P5, P6, N5, N6, N6P5 - N5P6, Delta2 (1,266 terms), Delta3 (88,721 terms) | Thm nohopf for DFC_R: only these smaller polynomials (Delta4, B2+, T are checked in Python by `nohopf`) |
| `sign_lemmas/` | a5, a6 of DFC from the reactions (Cauchy-Binet sum); Lemma A5 (474-term certificate); Prop. never (29 terms) and its mirror; a6 restricted to hMpE = 0, hMpF = 0 positive; sign lemmas for the 400-term a6 of DFC_R | Lemma A5, Prop. never, Cor. dfc (DFC) |
| `sign_lemmas_chain/` | coeffF NINE_R 6 equals the 400-term literal of the DFC_R sign lemmas (42 chunk theorems), plus forged-input tests | links the DFC_R sign lemmas to the reaction list |
| `stable_witnesses/` | `CexWitness.lean`: 21 of the 29 points of Prop. stable (extended characteristic polynomial with (lambda^2 + w^2) times a Hurwitz factor, core Hurwitz, transversality number); `StableCoreWitnessCheck.lean`: network pins and forgeries | Prop. stable, 21 of 29 points |

Not proved in Lean (argued in the papers or checked in Python): that the sparse-list operations are polynomial
arithmetic, the Kronecker decoding lemma, the Routh-Hurwitz criterion, the steady-state parametrisations, and the
large DFC_R polynomials.  The Python generators of `sign_lemmas` and `stable_witnesses` (`gen_*.py`) are kept for reference (the data files of the two `nohopf` projects were generated from expansions that are rechecked by the items `nohopf` and `nohopf-impl2`, and their generators are not included);
`sign_lemmas_chain/gen_ninerchain.py` is re-run by `build_lean.sh` and must reproduce its files byte for byte.
