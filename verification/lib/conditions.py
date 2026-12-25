"""The chart conditions of the low-frequency branch for DFC (decoy on M), as formulas in r_k, D_k.
The same function evaluates them on flint polynomials (builder 1) or on integers mod p (builder 2).
  E = -D6,  Ea_k = E r_k + r6 D_k,  Delta3 = r1 r2 r3 - r3^2 - r1^2 r4 + r1 r5,  N0 = r1 r2 r5 - r3 r5 - r1^2 r6
  FBZ0  = E*Z0  = Ea5 (r4 r5 - r3 r6) - Ea3 r5 r6
  FBKc  = E*K_c = r1 (Ea5 r5 - Ea4 r6) - r5 (Ea1 r5 - Ea4 r2)
  FBKm1 = E*K_m1 = Delta3 (r5 (Ea4 r4 - Ea3 r5) + r3 (Ea5 r5 - Ea4 r6)) - N0 * E*K_c
  Wz    = (E r2 + r6 D2) K0 + Delta3 (E r4 + r6 D4),  K0 = r1^2 r6 - r1 r2 r5 + r3 r5
  H2rp  = P_delta = (D3 r1 - D1 r3) r3 (r3^2 - 3 r1 r5) - r1 (D5 r1 - D1 r5)(r3^2 - 2 r1 r5)
  N5a   = E r2 (2 r2^2 - 9 r4) + r6 (2 D2 r2^2 - 3 D2 r4 - 6 r2 D4)      (Lemma R234(iii): H5, b1 < c3)
  H5r   = E (r2^2 - 6 r4) + r6 (D2 r2 - 6 D4)   (the weaker form "6 a4 <= a2 r2"; false on R0, used as a control)
"""
NAMES = ('FBZ0', 'FBKc', 'FBKm1', 'Wz', 'H2rp', 'N5a', 'H5r')


def value(name, r, D):
    r1, r2, r3, r4, r5, r6 = r[1:7]
    E = -D[6]
    Ea = [E * r[k] + r6 * D[k] for k in range(7)]
    D3 = r1 * r2 * r3 - r3 * r3 - r1 * r1 * r4 + r1 * r5
    if name == 'FBZ0':
        return Ea[5] * (r4 * r5 - r3 * r6) - Ea[3] * r5 * r6
    EKc = r1 * (Ea[5] * r5 - Ea[4] * r6) - r5 * (Ea[1] * r5 - Ea[4] * r2)
    if name == 'FBKc':
        return EKc
    if name == 'FBKm1':
        N0 = r1 * r2 * r5 - r3 * r5 - r1 * r1 * r6
        return D3 * (r5 * (Ea[4] * r4 - Ea[3] * r5) + r3 * (Ea[5] * r5 - Ea[4] * r6)) - N0 * EKc
    if name == 'Wz':
        K0 = r1 * r1 * r6 - r1 * r2 * r5 + r3 * r5
        return (E * r2 + r6 * D[2]) * K0 + D3 * (E * r4 + r6 * D[4])
    if name == 'H2rp':
        return (D[3] * r1 - D[1] * r3) * r3 * (r3 * r3 - 3 * r1 * r5) - r1 * (D[5] * r1 - D[1] * r5) * (r3 * r3 - 2 * r1 * r5)
    if name == 'N5a':
        return E * r2 * (2 * r2 * r2 - 9 * r4) + r6 * (2 * D[2] * r2 * r2 - 3 * D[2] * r4 - 6 * r2 * D[4])
    if name == 'H5r':
        return E * (r2 * r2 - 6 * r4) + r6 * (D[2] * r2 - 6 * D[4])
    raise ValueError(name)
