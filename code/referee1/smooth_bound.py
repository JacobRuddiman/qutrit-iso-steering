# Referee: size of the smoothing error term  E^eps = E_gamma[ sum_u pi_u v_u delta_u/(X_u+delta_u) ],  delta_u = eps^2 v_u
# (trace of the PSD matrix that bounds both corrections to the second-moment stationarity equation), and of the
# extra birth moment  sum_u pi_u E_plane[v_u m1(delta_u)],  m1 = mean of h_delta.  Both must tend to 0 and be equal.
import numpy as np
from mkframes import frames
from genmc import setup, C0, AA
from scipy import integrate
rng = np.random.default_rng(5); N = 400000
z = (rng.normal(size=(N, 3))+1j*rng.normal(size=(N, 3)))/np.sqrt(2)
for name in ['ONB', 'tetra4', 'haar7']:
    phi, p = frames()[name]; prs = setup(phi, p); X = np.abs(z@phi.conj().T)**2
    for e2 in (0.1, 0.01, 0.001, 0.0001):
        tot = 0
        for (j, k, c, pi, u) in prs:
            Xu = np.abs(z@u.conj())**2; v = C0+AA*(X[:, j]+X[:, k]); d = e2*v
            tot += pi*v*d/(Xu+d)
        print('%-7s eps^2=%-7g E^eps = %.5f +- %.5f' % (name, e2, tot.mean(), tot.std()/np.sqrt(N)))
