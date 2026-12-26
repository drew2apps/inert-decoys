# Inert decoys and the dual futile cycle

Papers, certificates and verifiers. Drew Carlson, ORCID [0009-0002-2198-2181](https://orcid.org/0009-0002-2198-2181).

An *inert decoy* is a species that binds one species of a reaction network and does nothing else. These four papers ask
when one slow decoy makes a bistable network oscillate, and answer it species by species for the dual futile cycle, the
two-site phosphorylation switch.

| paper | question |
|---|---|
| [1. General theory](papers/1-general-theory.pdf) ([supplement](papers/1-general-theory-supplement.pdf)) | When does one slow decoy make a bistable network oscillate? |
| [2. Classification](papers/2-classification.pdf) | Which species of the dual futile cycle can a decoy act on? |
| [3. Non-oscillation](papers/3-non-oscillation.pdf) | Where can the dual futile cycle not oscillate? |
| [4. n-site threshold](papers/4-n-site-threshold.pdf) | Why are three phosphorylation sites the threshold for a Hopf bifurcation? |

Papers 1 and 4 can be read first.

**Status.** Preprints, not peer reviewed. One part of paper 2 is conditional: for *reversible* binding, the statement that
decoys on M and Mpp never give an imaginary pair at a stable state assumes two polynomial inequalities, (OC1) and (OC2),
that are not yet certified. [LEDGER.md](LEDGER.md) says, claim by claim, what each result rests on.

## Check the computations

```
python3 -I check_manifest.py                              # every file has its recorded SHA-256
cd verification
pip install -r requirements.txt
python3 -I verify_all.py --only build,ns-base,stable       # a few minutes
python3 -I verify_all.py --quick --mem-mb 1500             # 55 items, 65 planted errors; about 45 minutes on 2 cores
python3 -I verify_all.py --list                            # cost of every item, the long ones included
```

[verification/STATEMENTS.md](verification/STATEMENTS.md) maps every computer-assisted statement to its check, or says why
there is none. The longest computations take tens of core-hours, and two items have never been run (`--list` marks them).

| folder | content |
|---|---|
| `papers/` | PDFs, and LaTeX sources in `papers/src` (`./build.sh`) |
| `verification/` | verifiers and certificates, including the 109 MB of layer certificates in `verification/data` |
| `supplementary/` | data and scripts that are not in the verification package; for Prop. 4.5 and Lemma B.5 of paper 2 see `d6-gated` and `second-root` in `supplementary/checks` |

## Citing, licence, AI assistance

Archived at Zenodo, <https://doi.org/10.5281/zenodo.25618084>; see `CITATION.cff`. Code is under Apache-2.0 (`LICENSE`); papers, certificates and data are under CC BY 4.0
(<https://creativecommons.org/licenses/by/4.0/>). The searches, certificates, verifiers, Lean files and drafts were
developed with the assistance of Claude (Anthropic) under the author's direction; each paper says so. The author is
responsible for the content. Corrections are welcome as issues.

## Versions

- 1.1.0: in paper 2, one of the three conditions left open for reversible binding is no longer needed. A new argument (Lemma B.5) avoids
  the root order that the old condition (OC1) was about. The two that remain, called (OC2) and (OC3) in version 1.0.0, are now (OC1)
  and (OC2), and the root conditions of Proposition 4.9 are now (R1)-(R4). Also corrected: the abstract of paper 2 and one sentence
  of paper 1 gave the number of open conditions in version 1.0.0 as four; it was three. The DOI above now always leads to the latest version.
- 1.0.0 (25 December 2026): first public version.
