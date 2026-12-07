# ONB, diffusion (h=0), whole family kappa in [3/4,12/11]: deterministic check that the output modulus law is exactly Exp(1)^3.
# Forward map (Xj0, Xk0, T) -> x(T) by integrating the ODE dX_i/dt = (1/3)(c0 + (c2+a) r - (a+kap) X_i) numerically (RK via solve_ivp),
# Jacobian by central differences; density = (1/3) birth(Xj0,Xk0) e^{-T} / |det J| compared with e^{-sum x} (x_l = min).
import numpy as np
from scipy.integrate import solve_ivp
def fwd(q, kap, a, c0, c2):
    xj, xk, T = q
    f = lambda t, X: (c0 + (c2 + a) * X.sum() - (a + kap) * X) / 3
    s = solve_ivp(f, [0, T], np.array([xj, xk, 0.0]), rtol=1e-12, atol=1e-14)
    return s.y[:, -1]
rng = np.random.default_rng(1); worst = 0
for kap in (0.75, 0.9, 1.0, 12 / 11):
    a = (3 + kap) / 10; c2 = (kap - 2 * a) / 3; c0 = 1 - 2 * (kap + a) / 3
    for trial in range(40):
        q = np.array([rng.exponential() * 2, rng.exponential() * 2, rng.exponential() + 0.05])
        x = fwd(q, kap, a, c0, c2)
        Jm = np.zeros((3, 3))
        for i in range(3):
            d = np.zeros(3); d[i] = 1e-5 * max(1, q[i])
            Jm[:, i] = (fwd(q + d, kap, a, c0, c2) - fwd(q - d, kap, a, c0, c2)) / (2 * d[i])
        birth = (c0 + c2 * (q[0] + q[1]) + a * (q[0] + q[1])) * np.exp(-q[0] - q[1])
        dens = birth / 3 * np.exp(-q[2]) / abs(np.linalg.det(Jm))
        # three planes (l = each index) are disjoint in output space (l = argmin), so compare directly
        ratio = dens / np.exp(-x.sum())
        worst = max(worst, abs(ratio - 1)); assert x[2] <= min(x[0], x[1]) + 1e-12
    print('kappa=%.4f a=%.4f c0=%.4f c2=%.4f : max |density ratio - 1| so far = %.2e' % (kap, a, c0, c2, worst))
