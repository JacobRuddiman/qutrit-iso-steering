# Exact (Gaussian-rational) check of the moment identity on random rational tight frames.
# Frame from the first 3 columns of a rational unitary (Cayley transform of a rational skew-Hermitian matrix).
# Per-pair birth moment (hand formula, verified by quadrature in det_check.py):
#   label j from plane {j,k}:  (g/2) Q + (g/4)(P_j - P_k) + (a/2)(P_j + P_k - Q),  Q = (P_j+P_k-P_jP_k-P_kP_j)/(1-c),  weight pi_jk = 3 p_j p_k (1-c)
# Then check  (1+kap/3) M + a D(M) - (c0 p_a + a tr M) I/3 == S_a  EXACTLY for M = p_a[(7/12) I + (5/4) P_a].
import sympy as sp, random
def frame(n, seed):
    random.seed(seed)
    A = sp.zeros(n, n)
    for i in range(n):
        for j in range(i, n):
            re = sp.Rational(random.randint(-5, 5), random.randint(1, 4)); im = sp.Rational(random.randint(-5, 5), random.randint(1, 4))
            if i == j: A[i, i] = sp.I * im
            else: A[i, j] = re + sp.I * im; A[j, i] = -re + sp.I * im
    Un = ((sp.eye(n) - A) * (sp.eye(n) + A).inv()).applyfunc(lambda e: sp.nsimplify(sp.simplify(e)))
    V = Un[:, :3]
    assert sp.simplify(V.H * V - sp.eye(3)) == sp.zeros(3, 3)
    P = []; p = []
    for j in range(n):
        r = V[j, :]; n2 = sp.simplify(sp.expand((r * r.H)[0, 0]))
        P.append((r.H * r / n2).applyfunc(lambda e: sp.simplify(sp.expand(e)))); p.append(n2 / 3)
    return P, p
kap, a, c0 = sp.Rational(3, 4), sp.Rational(3, 8), sp.Rational(1, 4); g = c0 + 3 * a
I3 = sp.eye(3)
for (n, seed) in [(4, 1), (6, 2), (7, 3)]:
    P, p = frame(n, seed)
    assert sp.simplify(sum(p) - 1) == 0 and sp.simplify(sum((p[j] * P[j] for j in range(n)), sp.zeros(3, 3)) - I3 / 3) == sp.zeros(3, 3)
    worst = 0
    for aa in range(n):
        S = sp.zeros(3, 3); mass = 0
        for k in range(n):
            if k == aa: continue
            c = sp.simplify((P[aa] * P[k]).trace())
            Q = (P[aa] + P[k] - P[aa] * P[k] - P[k] * P[aa]) / (1 - c)
            pi = 3 * p[aa] * p[k] * (1 - c)
            S += pi * (g / 2 * Q + g / 4 * (P[aa] - P[k]) + a / 2 * (P[aa] + P[k] - Q)); mass += pi / 2
        M = p[aa] * (sp.Rational(7, 12) * I3 + sp.Rational(5, 4) * P[aa])
        D = sum((p[j] * P[j] * M * P[j] for j in range(n)), sp.zeros(3, 3))
        res = ((1 + kap / 3) * M + a * D - (c0 * p[aa] + a * M.trace()) * I3 / 3 - S).applyfunc(sp.simplify)
        assert res == sp.zeros(3, 3), res
        assert sp.simplify(mass - p[aa]) == 0
    print('n=%d seed=%d: tight frame exact, masses exact, stationarity residual exactly 0 for all %d labels' % (n, seed, n))
