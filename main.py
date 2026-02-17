from scipy.optimize import differential_evolution
from solver_functions.rusanov import rusanov
import numpy as np


exact = np.loadtxt("Exact_Solution_Test_Case_1.txt")
X_exact = exact[:, 0]
rho_exact = exact[:, 2]


def objective(alpha):

    U_num, X = rusanov(alpha=alpha)

    rho_num = U_num[:, 0]   # correct indexing

    rho_exact_interp = np.interp(X, X_exact, rho_exact)

    print(rho_exact, rho_num)

    loss = np.mean((rho_num - rho_exact_interp)**2)

    print(f"alpha: {alpha}, loss: {loss}")

    if not np.isfinite(loss):
        return 1e6

    return loss



bounds = [
    (0.0, 2.0),
    (0.0, 2.0),
    (0.0, 2.0)
]


result = differential_evolution(
    objective,
    bounds,
    strategy='best1bin',
    maxiter=20,
    popsize=15,
    tol=1e-6
)

alpha_opt = result.x

print("\nOptimal alpha vector:", alpha_opt)
print("Final loss:", result.fun)
