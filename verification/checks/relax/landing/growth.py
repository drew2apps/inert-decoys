import sys, numpy as np
exec(open('tube.py').read().split("T, Tinv, Tf = make_T(P5n)")[0].replace("print(WHICH, 'steps', len(nodes) - 1, flush=True)", ""))
# variational growth in s along the approximate solution
def rhs(sv, Y):
    z = Y[:5]; Ph = Y[5:].reshape(5, 5)
    return np.concatenate([Fp(sv, z), (Fp_jac(sv, z) @ Ph).ravel()])
Y0 = np.concatenate([z0n, np.eye(5).ravel()])
sv_grid = [sg*x for x in [0.01, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.5, 2, 3, 4, 5, 6, 7, abs(s_end)]]
sol = solve_ivp(rhs, (sg*sig, s_end), Y0, method='Radau', rtol=1e-10, atol=1e-14, t_eval=[x for x in sv_grid if abs(x) <= abs(s_end)])
for i, sv in enumerate(sol.t):
    Ph = sol.y[5:, i].reshape(5, 5); ev = np.linalg.eigvals(Fp_jac(sv, sol.y[:5, i]))
    print('s=%.3f ||Phi||=%.3e  max Re eig(DzF)=%.3e' % (sv, np.linalg.norm(Ph, 2), ev.real.max()))
