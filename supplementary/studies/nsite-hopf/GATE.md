# Gate: what is known about Hopf bifurcations in the n-site sequential distributive cycle (n >= 3)

Network: one kinase E, one phosphatase F, substrate M0..Mn; for each site i, Mi + E -> MiE -> M(i+1) + E and
M(i+1) + F -> M(i+1)F -> Mi + F, with or without the unbinding reactions MiE -> Mi + E, M(i+1)F -> M(i+1) + F.
Mass action, all rate constants positive.

| Source | What it states | Binding | Status |
|---|---|---|---|
| Conradi, Mincheva, Shiu (2019); Conradi, Feliu, Mincheva (2020, arXiv 1905.08129) | No Hopf in four simplified two-site models; Hopf in mixed / cyclic mechanisms | n = 2 | refereed |
| Suwanmajo & Krishnan (2015, J R Soc Interface; PMC4590494) | Hopf in mixed two-site mechanisms; "not observed in a two-site ordered distributive mechanism" | n = 2 | refereed, numerical |
| Vassena, arXiv:2608.27081 v2 (14 Sep 2026) | No Hopf for the two-site cycle under mass action, reversible binding. Per the Mislan preprint, its Section 8 leaves n >= 3 open (the arXiv abstract page itself says nothing about n >= 3; the PDF was not read here). | n = 2, reversible | preprint |
| Mislan, hexagon:2610.00313v1 (17 Oct 2026; full PDF read as data) and GitHub mmislan/palomar-p064 | Network with Si-1 + E <-> Ci -> Si + E and Si + F <-> Di -> Si-1 + F, "6n positive rate constants" (reversible binding). Thm 3.1: explicit three-site family with a supercritical Hopf point (exact + interval certificate, l1 < 0). Thm 4.1 (site addition): regular perturbation in a small binding constant of the new site, block-triangular Jacobian at eps = 0, l1 unchanged; the new site is added with reversible binding. Lemma 4.5: n = 1 reduced Jacobian Hurwitz at every positive equilibrium (cites Angeli–Sontag). n = 2: cites Vassena. Irreversible binding is not treated as a variant; one remark says the limit of one dissociation constant to 0 is regular. Lean: an existential statement for n >= 3 (reversible) is formalised; Thm 4.1 for arbitrary parents is not. Marked "primarily AI-generated". | reversible only | preprint, unrefereed |
| Kaihnsa & Telek (2024, Bull Math Biol, PMC11534856) | Name the irreversible-binding network the "strongly irreversible n-site phosphorylation network" | naming | refereed |
| Banaji, Boros & Hofbauer, arXiv 2312.12897 | Thm 3.2: nondegenerate local bifurcations persist under enlargement E1 (adding a linearly dependent reaction with small rate); an unbinding reaction is the negative of its binding reaction | inheritance | refereed (SIADS) |
| Errami et al. (2015), Obatake et al. (2019), Feliu–Kaihnsa | Methods (Hopf via Hurwitz / Routh, network reductions); no n >= 3 sequential distributive Hopf statement found in what was read | | refereed |

Pages read: arXiv 2608.27081 abstract page, the Mislan PDF (hexagonmath.org/pdf/2610.00313v1, through a
summarising fetch, treated as data), the GitHub landing page (nothing run), arXiv 1905.08129 and PMC4590494 search
snippets. Vassena's PDF was not read. Further sources searched in an independent check: Conradi–Mincheva–Shiu 2019
(arXiv 1809.02886), Feliu–Kaihnsa 2024 (arXiv 2405.16179), Conradi–Mincheva 2024 (arXiv 2308.08524), Conradi–Shiu
review (arXiv 1705.10913, lists oscillations in the distributive n-site cycle as open); none treats n >= 3
sequential distributive.

## Verdict per variant

- **Reversible binding, n >= 3:** claimed with proof (Mislan 2026, unrefereed, partly formalised). Our certified n = 3
  reversible point (check `inert-binder-certified-hopf`) is an independent instance.
- **Irreversible binding (no unbinding reactions), n >= 3:** not found in the sources read. All positive-rate
  statements above require the unbinding constants to be positive; the irreversible network is a boundary face
  of that parameter space, and Hopf there does not follow from the reversible case.
- **Mixed variants (unbinding present for some complexes only):** not found in the sources read.

So the question is partly known. The open part (irreversible and mixed binding, all n >= 3) is attacked in
REPORT.md, together with an independent short argument for site addition.
