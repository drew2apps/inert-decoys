# Independent re-implementation for Conjecture 33(b), case D6 > 0 (DFC, X = M)

These scripts rebuild everything behind `../ci_s1.sh` with separate code and exact arithmetic only.

| script | what it does |
|---|---|
| `mybuild.py` | rebuilds p, r, D for X = M in DFC by differentiating the mass-action right-hand side; writes `mine_DFC_M.json` |
| `compare.py PKL` | checks that `mine_DFC_M.json` equals the polynomials stored in `../DFC_M.pkl` |
| `mydelta.py` | Delta1..Delta5 of Q_t = r + t*lam*D by first-column cofactor expansion; each checked at random rational points against Fraction Gaussian elimination and (Delta5) the resultant |
| `lemq_charts.py` | Lemma Q (quadratic-factor identities, n = 6, 7) symbolically; the D6 factorisation c0 = hMpE*hMpF*e; chart inverses |
| `mychart.py` | substitutes the three charts with its own routine and smaller per-slice multipliers (so a different polynomial from `../chart_check.py`) and counts negative coefficients slice by slice; logs `myP2.log`, `myP1a.log`, `myP1b.log` |
| `mirror.py` | the mirror symmetry M <-> Mpp, E <-> F, ME <-> MppF, MpE <-> MpF, a <-> b leaves p invariant identically |
| `exact_survey.py` | exact decision, for rational states with D6 < 0 < r6, of whether the curve Pst/(r6 r) enters the open second quadrant (statement (U) for all (u, v) at once) |
| `mq.py` | low-frequency expansion of Psi - Psi0: signs of P0 and M_q on {D6 < 0 < r6} (`mq.log`, `mq_polys.json`) |
| `s2prime.py` | numerical test of the one-parameter alternative (S2'): the pencil r - t P' has no imaginary root |
| `ubnd.py` | behaviour of Delta6 of Q_{u,v} near L = v r6 + u D6 = 0 |

Totals from `mychart.py` (no negative coefficient in any slice): P2 4,859,126 terms, P1a 32,148,741, P1b
175,054,531. The totals depend on the multipliers used to clear denominators; only the sign pattern matters.
