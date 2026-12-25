"""The two networks, typed once.  Every polynomial in this package is built from these reaction lists.

DFC   : dual futile cycle with irreversible binding (9 species, 8 reactions).
DFC_R : the same with reversible binding (8 + 4 reactions).

Flux coordinates at a steady state: the reaction-rate vector is v = sum_j c_j * (indicator of extreme cycle j);
h_s = 1/x_s.  The Jacobian is J = N diag(v) Y^T diag(h)  (N stoichiometric matrix, Y reactant matrix).
"""
SPECIES = ['M', 'Mp', 'Mpp', 'E', 'F', 'ME', 'MpE', 'MppF', 'MpF']
REACTIONS = [('M+E', 'ME'), ('ME', 'Mp+E'), ('Mp+E', 'MpE'), ('MpE', 'Mpp+E'),
             ('Mpp+F', 'MppF'), ('MppF', 'Mp+F'), ('Mp+F', 'MpF'), ('MpF', 'M+F')]
CYCLES = [[0, 1, 6, 7], [2, 3, 4, 5]]
NETWORKS = {
    'DFC': (REACTIONS, CYCLES),
    'DFC_R': (REACTIONS + [('ME', 'M+E'), ('MpE', 'Mp+E'), ('MppF', 'Mpp+F'), ('MpF', 'Mp+F')],
              CYCLES + [[0, 8], [2, 9], [4, 10], [6, 11]]),
}


def matrices(net):
    """stoichiometric matrix N and reactant matrix Y (species x reactions); checks the cycles lie in ker N."""
    rx, cyc = NETWORKS[net]
    ix = {s: i for i, s in enumerate(SPECIES)}
    N = [[0] * len(rx) for _ in SPECIES]
    Y = [[0] * len(rx) for _ in SPECIES]
    for j, (a, b) in enumerate(rx):
        for s in a.split('+'):
            N[ix[s]][j] -= 1
            Y[ix[s]][j] += 1
        for s in b.split('+'):
            N[ix[s]][j] += 1
    for cy in cyc:
        assert all(sum(N[i][k] for k in cy) == 0 for i in range(len(SPECIES))), ('cycle not in ker N', cy)
    return rx, cyc, N, Y


def names(net):
    return ['c%d' % j for j in range(len(NETWORKS[net][1]))] + ['h' + s for s in SPECIES]
