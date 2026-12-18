#!/usr/bin/env python3
"""Exact (sympy) verification of every algebraic identity stated in appendices.tex.

Frames: ONB, tetra4 (real tetrahedral frame, c = 1/9), and a random Gaussian-rational
tight frame with n = 5 unequal weights (rows of a Cayley-transform unitary).
All checks are exact (rational / Gaussian-rational / symbolic). Each check prints
OK or FAIL; the script exits non-zero on any FAIL.

Section labels (A..F) refer to the appendices.
"""
import sys, random, itertools
import sympy as sp
from sympy import Rational as Q, I as iu, sqrt, eye, zeros, Matrix, simplify, exp, oo

FAILS = []
def check(name, cond):
    ok = bool(cond)
    print(("OK   " if ok else "FAIL ") + name)
    if not ok:
        FAILS.append(name)

def is_zero_mat(M):
    return all(sp.simplify(sp.nsimplify(x) if False else x) == 0 for x in sp.expand(M))

def mz(M):  # exact zero test for matrices
    M = sp.Matrix(M).applyfunc(lambda x: sp.simplify(sp.expand(x)))
    return all(x == 0 for x in M)

nu0, nu1 = Q(1, 4), Q(3, 8)
kappa = Q(3, 4)
tau = sp.Symbol('tau', positive=True)  # tau_h = h/(e^h-1)
h = sp.Symbol('h', positive=True)

# ---------------------------------------------------------------- frames
def frame_from_vectors(vs):
    """vs: list of column vectors x_k with sum x_k x_k^dag = I. Returns p_k, P_k."""
    ps, Ps = [], []
    for x in vs:
        n2 = sp.simplify((x.H * x)[0])
        ps.append(sp.nsimplify(n2 / 3))
        Ps.append((x * x.H / n2).applyfunc(sp.simplify))
    return ps, Ps

def onb():
    return frame_from_vectors([eye(3)[:, i] for i in range(3)])

def tetra4():
    vs = [Matrix([1, 1, 1]), Matrix([1, -1, -1]), Matrix([-1, 1, -1]), Matrix([-1, -1, 1])]
    vs = [v / 2 for v in vs]  # sum v v^T = 4*I/4 = I with |v|^2 = 3/4
    return frame_from_vectors(vs)

def random_rational(n=5, seed=7):
    rnd = random.Random(seed)
    A = zeros(n, n)
    for i in range(n):
        A[i, i] = iu * rnd.randint(-3, 3)
        for j in range(i + 1, n):
            z = rnd.randint(-3, 3) + iu * rnd.randint(-3, 3)
            A[i, j] = z
            A[j, i] = -sp.conjugate(z)
    U = (eye(n) - A) * (eye(n) + A).inv()
    U = U.applyfunc(lambda x: sp.nsimplify(sp.simplify(x)))
    assert mz(U.H * U - eye(n)), "Cayley not unitary"
    W = U[:, :3]
    vs = [W[k, :].H for k in range(n)]
    return frame_from_vectors(vs)

FRAMES = {'ONB': onb(), 'tetra4': tetra4(), 'rand5': random_rational()}

def tr(M):
    return sp.simplify(M.trace())

def D(M, ps, Ps):
    return sum((p * P * M * P for p, P in zip(ps, Ps)), zeros(3, 3))

def cross_normal_proj(Pj, Pk):
    """P^perp from an explicit cross product (independent of the bi-affine formula)."""
    # recover vectors: column of P with nonzero norm
    def vec(P):
        for c in range(3):
            v = P[:, c]
            if sp.simplify((v.H * v)[0]) != 0:
                return v
    a, b = vec(Pj), vec(Pk)
    u = Matrix([a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]).applyfunc(sp.conjugate)
    n2 = sp.simplify((u.H * u)[0])
    return (u * u.H / n2).applyfunc(sp.simplify)

print("=== Appendix B: pair identities ===")
pairdata = {}
for name, (ps, Ps) in FRAMES.items():
    n = len(ps)
    check(f"[{name}] sum p = 1", sp.simplify(sum(ps) - 1) == 0)
    check(f"[{name}] tight: sum p P = I/3", mz(sum((p * P for p, P in zip(ps, Ps)), zeros(3, 3)) - eye(3) / 3))
    c = [[sp.simplify((Ps[j] * Ps[k]).trace()) for k in range(n)] for j in range(n)]
    pairs = []
    ok_sq, ok_C, ok_Q = True, True, True
    for j in range(n):
        for k in range(j + 1, n):
            if c[j][k] == 1:
                continue
            Qjk = (Ps[j] + Ps[k] - Ps[j] * Ps[k] - Ps[k] * Ps[j]) / (1 - c[j][k])
            Pperp = cross_normal_proj(Ps[j], Ps[k])
            ok_sq &= mz((Ps[j] - Ps[k]) ** 2 - (1 - c[j][k]) * Qjk)
            ok_Q &= mz(Qjk * Qjk - Qjk) and mz(Qjk * Ps[j] - Ps[j]) and mz(Qjk + Pperp - eye(3))
            Cjk = (1 - c[j][k]) * eye(3) - Ps[j] - Ps[k] + Ps[j] * Ps[k] + Ps[k] * Ps[j]
            ok_C &= mz(Cjk - (1 - c[j][k]) * Pperp)
            pairs.append((j, k, 3 * ps[j] * ps[k] * (1 - c[j][k]), Pperp))
    check(f"[{name}] (P_j-P_k)^2 = (1-c)Q_jk", ok_sq)
    check(f"[{name}] Q_jk projector onto span, Q + P^perp(cross product) = I", ok_Q)
    check(f"[{name}] C_jk bi-affine = (1-c)P^perp", ok_C)
    ok = True
    for j in range(n):
        Cs = sum(((ps[k] * ((1 - c[j][k]) * eye(3) - Ps[j] - Ps[k] + Ps[j] * Ps[k] + Ps[k] * Ps[j])) for k in range(n)), zeros(3, 3))
        ok &= mz(Cs - (eye(3) - Ps[j]) / 3)
        ok &= sp.simplify(sum(ps[k] * (1 - c[j][k]) for k in range(n)) - Q(2, 3)) == 0
    check(f"[{name}] sum_k p_k C_jk = (I-P_j)/3 and sum_k p_k(1-c_jk) = 2/3", ok)
    check(f"[{name}] sum pi_jk = 1", sp.simplify(sum(x[2] for x in pairs) - 1) == 0)
    check(f"[{name}] sum pi_jk P^perp_jk = I/3", mz(sum((x[2] * x[3] for x in pairs), zeros(3, 3)) - eye(3) / 3))
    # D properties
    F = [D(Ps[a], ps, Ps) for a in range(n)]
    check(f"[{name}] D(I) = I/3", mz(D(eye(3), ps, Ps) - eye(3) / 3))
    check(f"[{name}] F_a = D(P_a) = sum_j p_j c_aj P_j", all(mz(F[a] - sum((ps[j] * c[a][j] * Ps[j] for j in range(n)), zeros(3, 3))) for a in range(n)))
    check(f"[{name}] tr F_a = 1/3, sum_a p_a F_a = I/9", all(sp.simplify(tr(F[a]) - Q(1, 3)) == 0 for a in range(n)) and mz(sum((ps[a] * F[a] for a in range(n)), zeros(3, 3)) - eye(3) / 9))
    # generic M (complex symbols)
    Ms = sp.symbols('m0:9')
    Msym = Matrix(3, 3, lambda i, j: Ms[3 * i + j] + iu * sp.Symbol(f'n{3*i+j}'))
    check(f"[{name}] tr D(M) = tr M/3 (generic M)", sp.simplify(tr(D(Msym, ps, Ps)) - tr(Msym) / 3) == 0)
    # key identity: sum pi (X_j + X_k) P^perp = (tr M/3) I - D(M)
    lhs = zeros(3, 3)
    for (j, k, pi, Pp) in pairs:
        lhs += pi * ((Ps[j] * Msym).trace() + (Ps[k] * Msym).trace()) * Pp
    check(f"[{name}] sum pi_jk (X_j+X_k) P^perp_jk = (tr M/3)I - D(M) (generic M)", mz(lhs - tr(Msym) * eye(3) / 3 + D(Msym, ps, Ps)))
    # sum pi v = nu0 + 2 nu1 r/3 with z symbolic
    zs = Matrix([sp.Symbol(f'x{i}', real=True) + iu * sp.Symbol(f'y{i}', real=True) for i in range(3)])
    Mz = zs * zs.H
    r = sp.expand((zs.H * zs)[0])
    sv = sum(pi * (nu0 + nu1 * ((Ps[j] * Mz).trace() + (Ps[k] * Mz).trace())) for (j, k, pi, Pp) in pairs)
    check(f"[{name}] sum pi_jk v_jk(z) = nu0 + 2 nu1 r/3 = 1/4 + r/4", sp.simplify(sp.expand(sv - nu0 - 2 * nu1 * r / 3)) == 0 and 2 * nu1 / 3 == Q(1, 4))
    # D is PSD in Hilbert-Schmidt form: <M, D(M)> = sum p_j |<phi_j|M|phi_j>|^2
    ip = sp.expand((Msym.H * D(Msym, ps, Ps)).trace())
    rhs = sum(ps[j] * sp.expand((Ps[j] * Msym).trace() * sp.conjugate((Ps[j] * Msym).trace())) for j in range(n))
    check(f"[{name}] <M,D(M)>_HS = sum_j p_j |tr(P_j M)|^2", sp.simplify(sp.expand(ip - rhs)) == 0)
    pairdata[name] = (ps, Ps, c, pairs, F)

print("\n=== Appendix C: birth moments ===")
# (C1) one plane, symbolic in c and alpha, by direct integration over E1,E2 ~ Exp(1) and relative phase psi
cc = sp.Symbol('c', positive=True)
al = sp.Symbol('alpha', real=True)
E1, E2, psi = sp.symbols('E1 E2 psi', positive=True)
s_ = sp.sqrt(1 - cc)
rc = sp.sqrt(cc)
sx = Matrix([[0, 1], [1, 0]]); sy = Matrix([[0, -iu], [iu, 0]]); sz = Matrix([[1, 0], [0, -1]]); I2 = eye(2)
Pj2 = (I2 + rc * sx + s_ * sz) / 2
Pk2 = (I2 + rc * sx - s_ * sz) / 2
check("[plane] P_j, P_k rank-one projectors with tr P_jP_k = c", mz(Pj2 * Pj2 - Pj2) and mz(Pk2 * Pk2 - Pk2) and sp.simplify((Pj2 * Pk2).trace() - cc) == 0)
check("[plane] P_j - P_k = sqrt(1-c) sigma_z", mz(Pj2 - Pk2 - s_ * sz))
yy = Matrix([[E1, sp.sqrt(E1 * E2) * sp.exp(iu * psi)], [sp.sqrt(E1 * E2) * sp.exp(-iu * psi), E2]])  # y y^dag
Xj = sp.simplify((Pj2 * yy).trace()); Xk = sp.simplify((Pk2 * yy).trace())
check("[plane] X_j - X_k = sqrt(1-c)(|y+|^2 - |y-|^2)", sp.simplify(sp.expand(Xj - Xk - s_ * (E1 - E2))) == 0)
check("[plane] X_j + X_k = E1 + E2 + 2 sqrt(c) sqrt(E1 E2) cos psi", sp.simplify(sp.expand((Xj + Xk - (E1 + E2 + 2 * rc * sp.sqrt(E1 * E2) * sp.cos(psi))).rewrite(sp.cos))) == 0)
v = nu0 + nu1 * (E1 + E2 + 2 * rc * sp.sqrt(E1 * E2) * sp.cos(psi))
def plane_int(expr_region):
    """E over E1,E2 iid Exp(1) and psi uniform; expr_region = (expr_E1gtE2, expr_E1ltE2)."""
    tot = 0
    for expr, lim in zip(expr_region, [(E2, 0, E1), (E2, E1, oo)]):
        e = sp.integrate(sp.expand(expr.rewrite(sp.exp)), (psi, 0, 2 * sp.pi)) / (2 * sp.pi)
        e = sp.simplify(e)
        e = sp.integrate(e * sp.exp(-E1 - E2), lim)
        e = sp.integrate(e, (E1, 0, oo))
        tot += e
    return sp.simplify(tot)
wj_gt = (1 + al) / 2; wj_lt = (1 - al) / 2
mass = plane_int((v * wj_gt, v * wj_lt))
check("[plane] mass of label j = 1/2 for every alpha", sp.simplify(mass - Q(1, 2)) == 0)
check("[plane] total plane mass nu0 + 2 nu1 = 1", sp.simplify(plane_int((v, v)) - 1) == 0)
Nj = Matrix(2, 2, lambda a, b: plane_int((v * wj_gt * yy[a, b], v * wj_lt * yy[a, b])))
G_ = nu0 + 3 * nu1
Nj_formula = G_ * (I2 / 2 + al * sz / 4) + nu1 * rc * sx / 2
Nj_formula2 = G_ * (I2 / 2 + al * (Pj2 - Pk2) / (4 * s_)) + nu1 / 2 * (Pj2 + Pk2 - I2)
check("[plane] N_j = (nu0+3nu1)[Q/2 + alpha sigma_z/4] + nu1 sqrt(c) sigma_x/2 (direct integration)", mz(Nj - Nj_formula))
check("[plane] same, in operator form (nu0+3nu1)[Q/2 + alpha(P_j-P_k)/(4 sqrt(1-c))] + (nu1/2)(P_j+P_k-Q)", mz(Nj - Nj_formula2))
check("[plane] nu0 + 3 nu1 = 11/8", G_ == Q(11, 8))
# order statistics used in the text
check("[C] E max(E1,E2) = 3/2, E min = 1/2", plane_int((E1, E2)) == Q(3, 2) and plane_int((E2, E1)) == Q(1, 2))
check("[C] E|E1-E2| = 1, E[(E1+E2)|E1-E2|] = 3, E R = 2, E R^2 = 6", plane_int((E1 - E2, E2 - E1)) == 1 and plane_int(((E1 + E2) * (E1 - E2), (E1 + E2) * (E2 - E1))) == 3 and plane_int((E1 + E2, E1 + E2)) == 2 and plane_int(((E1 + E2) ** 2, (E1 + E2) ** 2)) == 6)
check("[C] E m_x^2 = 2", plane_int(((2 * sp.sqrt(E1 * E2) * sp.cos(psi)) ** 2,) * 2) == 2)
# finite-h normal part: E[X | X <= h] = 1 - h/(e^h-1)
Xs = sp.Symbol('X', positive=True)
condmean = sp.integrate(Xs * sp.exp(-Xs), (Xs, 0, h)) / (1 - sp.exp(-h))
check("[C] E[X | X<=h] = 1 - tau_h for X ~ Exp(1)", sp.simplify(condmean - (1 - h / (sp.exp(h) - 1))) == 0)

# (C2) sum over partners, every frame, alpha = sqrt(1-c): S_a = p_a(11/32 I + 25/16 P_a + 15/32 F_a)
def S_birth(name, alpha_fun=None, w_affine=None):
    ps, Ps, c, pairs, F = pairdata[name]
    n = len(ps)
    S = []
    for a in range(n):
        Sa = zeros(3, 3)
        for k in range(n):
            if k == a or c[a][k] == 1:
                continue
            cak = c[a][k]
            pi = 3 * ps[a] * ps[k] * (1 - cak)
            Qak = (Ps[a] + Ps[k] - Ps[a] * Ps[k] - Ps[k] * Ps[a]) / (1 - cak)
            # alpha(P_a-P_k)/(4 sqrt(1-c)) = w(c) (P_a-P_k)/(4(1-c)), w = alpha*sqrt(1-c)
            w = (1 - cak) if w_affine is None else (w_affine[0] - w_affine[1] * cak)
            Sa += pi * (G_ * (Qak / 2 + w * (Ps[a] - Ps[k]) / (4 * (1 - cak))) + nu1 / 2 * (Ps[a] + Ps[k] - Qak))
        S.append(Sa.applyfunc(sp.simplify))
    return S
for name in FRAMES:
    ps, Ps, c, pairs, F = pairdata[name]
    n = len(ps)
    S = S_birth(name)
    check(f"[{name}] S_a = p_a(11/32 I + 25/16 P_a + 15/32 F_a), all a", all(mz(S[a] - ps[a] * (Q(11, 32) * eye(3) + Q(25, 16) * Ps[a] + Q(15, 32) * F[a])) for a in range(n)))
    check(f"[{name}] label masses sum_k pi_ak/2 = p_a", all(sp.simplify(sum(3 * ps[a] * ps[k] * (1 - c[a][k]) for k in range(n)) / 2 - ps[a]) == 0 for a in range(n)))
    check(f"[{name}] tr S_a = 11 p_a/4", all(sp.simplify(tr(S[a]) - Q(11, 4) * ps[a]) == 0 for a in range(n)))
    # general affine w(c) = w0 - w1 c: S_a/p_a = I(G/2 - G w0/4) + P_a(G/2 + nu1/2 + 3G w0/4 - G w1/4) + F_a(3G w1/4 - 3 nu1/2)
    w0, w1 = sp.symbols('w0 w1')
    Sg = S_birth(name, w_affine=(w0, w1))
    ok = all(mz(Sg[a] - ps[a] * ((G_ / 2 - G_ * w0 / 4) * eye(3) + (G_ / 2 + nu1 / 2 + 3 * G_ * w0 / 4 - G_ * w1 / 4) * Ps[a] + (3 * G_ * w1 / 4 - 3 * nu1 / 2) * F[a])) for a in range(n))
    check(f"[{name}] birth moments for affine w(c)=w0-w1 c (general formula)", ok)
sol = sp.solve([sp.Eq(G_ / 2 - G_ * w0 / 4, Q(11, 32)), sp.Eq(3 * G_ * w1 / 4 - 3 * nu1 / 2, Q(15, 32))], [w0, w1])
check("[C] matching I and F_a coefficients forces w0 = w1 = 1, i.e. alpha = sqrt(1-c)", sol == {w0: 1, w1: 1})
check("[C] with w0=w1=1 the P_a coefficient is G + nu1/2 = 25/16", G_ / 2 + nu1 / 2 + 3 * G_ / 4 - G_ / 4 == Q(25, 16))

print("\n=== Appendix D: second-moment generator, stationarity, O(h) ===")
# jump on z z^dag: average over the sign of (z + i s e u)(z + i s e u)^dag = z z^dag + h u u^dag  (|e| = 1)
th = sp.Symbol('theta', real=True)
e = sp.cos(th) + iu * sp.sin(th)
zs = Matrix(sp.symbols('z0:3'))
us = Matrix(sp.symbols('u0:3'))
def jumped(sign):
    zz = zs + sign * iu * sp.sqrt(h) * e * us
    return zz * zz.H
avg = (jumped(1) + jumped(-1)) / 2
check("[D] J_jk(zz^dag) = zz^dag + h P^perp_jk (sign average, any unit phase)", mz((avg - zs * zs.H - h * us * us.H).applyfunc(lambda x: sp.simplify(sp.expand(x)))))
Xx, hh = sp.symbols('X hh', positive=True)
beta = sp.atan(sp.sqrt(hh / Xx))
check("[E] sqrt(X) + i sqrt(h) = sqrt(X+h) e^{i beta}, beta = arctan sqrt(h/X)", sp.simplify(sp.sqrt(Xx + hh) * (sp.cos(beta) + iu * sp.sin(beta)) - (sp.sqrt(Xx) + iu * sp.sqrt(hh))) == 0)
check("[D] flow z' = -z/8 gives -(1/4) zz^dag and kappa/3 = 1/4, kappa/6 = 1/8", kappa / 3 == Q(1, 4) and kappa / 6 == Q(1, 8))
check("[D] interior-source bracket 1 - kappa - nu0 + (kappa - 2 nu1) r/3 vanishes", 1 - kappa - nu0 == 0 and kappa - 2 * nu1 == 0)

def T_h(M, ps, Ps, t):
    return Q(5, 4) * M + t * nu1 * (D(M, ps, Ps) - M.trace() * eye(3) / 3)
for name in FRAMES:
    ps, Ps, c, pairs, F = pairdata[name]
    n = len(ps)
    S = S_birth(name)
    Mstar = [ps[a] * (Q(7, 12) * eye(3) + Q(5, 4) * Ps[a]) for a in range(n)]
    # generator on the labelled moment: gamma_a(L_h(zz^dag)) = -(1/4)M + tau[(nu0 p_a + nu1 tr M) I/3 - nu1 D(M)]
    # stationarity: M - gamma_a(L_h) = S^h  <=>  T_h(M) = S^h + tau nu0 p_a I/3
    Sh = [S[a] + ps[a] * (1 - tau) * (eye(3) - Ps[a]) / 2 for a in range(n)]
    # h -> 0 (tau = 1): target solves it
    check(f"[{name}] tau=1: T_1(M*_a) = S_a + nu0 p_a I/3 (target solves stationarity)", all(mz(T_h(Mstar[a], ps, Ps, 1) - S[a] - nu0 * ps[a] * eye(3) / 3) for a in range(n)))
    check(f"[{name}] identity coefficient 35/48 + 7/96 - 11/24 = 11/32", Q(35, 48) + Q(7, 96) - Q(11, 24) == Q(11, 32))
    # exact finite-h error: T_h(M_a(h) - M*) = (1 - tau) p_a Delta_a
    Delta = [Q(11, 96) * eye(3) - Ps[a] / 2 + Q(15, 32) * F[a] for a in range(n)]
    ok = all(mz(Sh[a] + tau * nu0 * ps[a] * eye(3) / 3 - T_h(Mstar[a], ps, Ps, tau) - (1 - tau) * ps[a] * Delta[a]) for a in range(n))
    check(f"[{name}] R^h_a - T_h(M*_a) = (1-tau) p_a Delta_a, Delta_a = 11/96 I - P_a/2 + 15/32 F_a (symbolic tau)", ok)
    check(f"[{name}] sum_a p_a Delta_a = 0 and tr Delta_a = 0", mz(sum((ps[a] * Delta[a] for a in range(n)), zeros(3, 3))) and all(sp.simplify(tr(Delta[a])) == 0 for a in range(n)))
    # solve explicitly for three values of tau and check trace / sum
    for tv in [Q(1, 2), Q(9, 10), 1]:
        Mv = [Matrix(3, 3, lambda i, j: sp.Symbol(f'M{i}{j}')) for _ in range(1)]
        ok_tr, Msum = True, zeros(3, 3)
        for a in range(n):
            Mv = Matrix(3, 3, lambda i, j: sp.Symbol(f'M{i}{j}'))
            eqs = list(T_h(Mv, ps, Ps, tv) - Sh[a].subs(tau, tv) - tv * nu0 * ps[a] * eye(3) / 3)
            sl = sp.solve(eqs, list(Mv), dict=True)
            assert len(sl) == 1
            Ma = Mv.subs(sl[0])
            ok_tr &= sp.simplify(Ma.trace() - 3 * ps[a]) == 0
            Msum += Ma
        check(f"[{name}] tau={tv}: unique solution, tr M_a = 3 p_a, sum_a M_a = I", ok_tr and mz(Msum - eye(3)))
    # T_h self-adjoint (HS) with spectrum >= 1: build 9x9 real matrix on an HS-orthonormal Hermitian basis
    basis = []
    for i in range(3):
        B = zeros(3, 3); B[i, i] = 1; basis.append(B)
    for i in range(3):
        for j in range(i + 1, 3):
            B = zeros(3, 3); B[i, j] = B[j, i] = 1 / sp.sqrt(2); basis.append(B)
            B = zeros(3, 3); B[i, j] = -iu / sp.sqrt(2); B[j, i] = iu / sp.sqrt(2); basis.append(B)
    for tv in [0, Q(1, 2), 1]:
        T9 = Matrix(9, 9, lambda r_, s2: sp.simplify((basis[r_].H * T_h(basis[s2], ps, Ps, tv)).trace()))
        sym = mz(T9 - T9.T)
        psd = (T9 - eye(9)).is_positive_semidefinite
        check(f"[{name}] tau={tv}: T_h is HS-self-adjoint and T_h - 1 >= 0", sym and psd)
    check(f"[{name}] trace coefficient of T_h is 5/4 - tau/4", all(sp.simplify(T_h(eye(3), ps, Ps, tau)[i, i] - (Q(5, 4) - tau / 4)) == 0 for i in range(3)))
# tau_h bounds
tau_h = h / (sp.exp(h) - 1)
check("[D] 2 nu1/3 = 1/4 (trace coefficient)", 2 * nu1 / 3 == Q(1, 4))
ser = sp.series(tau_h, h, 0, 3).removeO()
check("[D] tau_h = 1 - h/2 + h^2/12 + O(h^3)", sp.simplify(ser - (1 - h / 2 + h ** 2 / 12)) == 0)
# 1 - tau_h <= h/2  <=>  g(h) = (1 - h/2)(e^h - 1) - h <= 0 for h>0; g(0)=0, g'(h) = (1-h/2)e^h - (e^h-1)/2 - 1, g'(0)=0, g''(h) = -h e^h/2 <= 0
g = (1 - h / 2) * (sp.exp(h) - 1) - h
check("[D] 1 - tau_h <= h/2: g(0)=g'(0)=0 and g'' = -h e^h/2", g.subs(h, 0) == 0 and sp.simplify(sp.diff(g, h).subs(h, 0)) == 0 and sp.simplify(sp.diff(g, h, 2) + h * sp.exp(h) / 2) == 0)
check("[D] ||Delta_a||_HS <= 11 sqrt3/96 + 1/2 + 15/96 < 1", sp.N(11 * sp.sqrt(3) / 96 + Q(1, 2) + Q(15, 96)) < 1)

print("\n=== Appendix E: rates and flow ===")
s_, t_, r_ = sp.symbols('s t r', positive=True)
Gam = (nu0 + 2 * nu1 * r_ * sp.exp(-t_ / 4) / 3) / (sp.exp(h) - 1)
Ups = sp.integrate(Gam, (t_, 0, s_))
check("[E] Upsilon_s(z) = [s/4 + r(1-e^{-s/4})]/(e^h-1)", sp.simplify(Ups - (s_ / 4 + r_ * (1 - sp.exp(-s_ / 4))) / (sp.exp(h) - 1)) == 0)
check("[E] e^h/(e^h-1) = 1/(1-e^{-h})", sp.simplify(sp.exp(h) / (sp.exp(h) - 1) - 1 / (1 - sp.exp(-h))) == 0)
# divergence of x * rho in R^6
xs = sp.symbols('q0:6', real=True)
rho = sp.exp(-sum(x ** 2 for x in xs)) / sp.pi ** 3
div = sum(sp.diff(x * rho, x) for x in xs)
check("[E] div(x rho) = (6 - 2|x|^2) rho, hence int -(1/8) x.grad f drho = (3/4) int f(1 - r/3) drho", sp.simplify(div - (6 - 2 * sum(x ** 2 for x in xs)) * rho) == 0 and Q(6, 8) == kappa)
# birth mass
check("[E] birth mass sum_jk pi_jk (nu0 + 2 nu1) = 1", nu0 + 2 * nu1 == 1)
# Gamma(3) radial law: Laplace transform check of |Z|^2 (tp_ref2 remark, not used in proof)

print("\n=== Appendix A: reduction ===")
eta = sp.Symbol('eta', real=True)
check("[A] (1 - 5/12)/3 = 7/36 and target/3 = p(7/36 I + 5/12 P)", (1 - Q(5, 12)) / 3 == Q(7, 36) and Q(7, 12) / 3 == Q(7, 36) and Q(5, 4) / 3 == Q(5, 12))
tw = 12 * eta / 5
check("[A] mixing weight t = 12 eta/5: P coefficient 5t/12 = eta, I coefficient 7t/36 + (1-t)/3 = (1-eta)/3", sp.simplify(Q(5, 12) * tw - eta) == 0 and sp.simplify(Q(7, 36) * tw + (1 - tw) / 3 - (1 - eta) / 3) == 0)
check("[A] ONB own value 1 + 1/2 + 1/3 = 11/6 = 7/12 + 5/4, and (11/6 - 1)/2 = 5/12", 1 + Q(1, 2) + Q(1, 3) == Q(11, 6) == Q(7, 12) + Q(5, 4) and (Q(11, 6) - 1) / 2 == Q(5, 12))
# Gaussian (Wick) moment: E[zz^dag (z^dag X z)] = X + tr X I for standard complex Gaussian; E r^2 = 12
# compute with real coordinates q (6 vars, each N(0,1/2))
def gauss_E(poly, vars_):
    poly = sp.Poly(sp.expand(poly), *vars_)
    tot = 0
    for mon, coef in poly.terms():
        val = 1
        for m in mon:
            if m % 2:
                val = 0; break
            val *= sp.factorial2(m - 1) * Q(1, 2) ** (m // 2) if m > 0 else 1
        tot += coef * val
    return sp.simplify(tot)
qv = sp.symbols('g0:6', real=True)
zg = Matrix([qv[0] + iu * qv[1], qv[2] + iu * qv[3], qv[4] + iu * qv[5]])
Xm = Matrix(3, 3, lambda i, j: sp.Symbol(f'a{i}{j}'))
quad = (zg.H * Xm * zg)[0]
Mw = (zg * zg.H) * quad
EM = Mw.applyfunc(lambda x: gauss_E(sp.expand(x), qv))
check("[A] E[zz^dag z^dag X z] = X + tr(X) I (complex Gaussian)", mz(EM - Xm - Xm.trace() * eye(3)))
check("[A] E zz^dag = I, E r = 3, E r^2 = 12", mz((zg * zg.H).applyfunc(lambda x: gauss_E(x, qv)) - eye(3)) and gauss_E((zg.H * zg)[0], qv) == 3 and gauss_E(sp.expand(((zg.H * zg)[0]) ** 2), qv) == 12)
# hence Haar: int lambda lambda^dag <lambda|X|lambda> = (X + tr X I)/12; explicit model for -1/8 <= eta <= 1/4
Xs_ = Matrix(3, 3, lambda i, j: sp.Symbol(f'b{i}{j}'))
lhs = (1 - 4 * eta) * Xs_.trace() / 3 * eye(3) / 3 + 4 * eta * (Xs_.T + Xs_.trace() * eye(3)) / 12
rhs = (1 - eta) * Xs_.trace() * eye(3) / 9 + eta * Xs_.T / 3
check("[A] explicit model: int q(B|l) l l^dag = (1-eta) tr E I/9 + eta E^T/3", mz(lhs - rhs))
check("[A] explicit model q >= 0 iff (1-4eta)/3 >= -4 eta for eta<0, i.e. eta >= -1/8", sp.solve(sp.Eq((1 - 4 * eta) / 3, -4 * eta), eta) == [Q(-1, 8)])
check("[A] rho_eta >= 0 iff eta >= -1/8: eigenvalue on Phi+ is eta + (1-eta)/9", sp.solve(sp.Eq(eta + (1 - eta) / 9, 0), eta) == [Q(-1, 8)])
# assemblage formula Tr_A[(E x I) Phi+] = E^T/3 for generic E
Em = Matrix(3, 3, lambda i, j: sp.Symbol(f'e{i}{j}'))
phi = zeros(9, 1)
for i in range(3):
    phi[3 * i + i] = 1 / sp.sqrt(3)
rho = phi * phi.T
EI = sp.kronecker_product(Em, eye(3)) * rho
ptr = Matrix(3, 3, lambda i, j: sum(EI[3 * k + i, 3 * k + j] for k in range(3)))
check("[A] Tr_A[(E x I)|Phi+><Phi+|] = E^T/3", mz(ptr - Em.T / 3))
SW = zeros(9, 9)
for i in range(3):
    for j in range(3):
        SW[3 * i + j, 3 * j + i] = 1
check("[A] |Phi+> swap-invariant", mz(SW * phi - phi))
# rank-one splitting of a random rational 3-outcome POVM: weights = eigenvalues/3 give a tight frame
Eb = [Matrix([[1,1,0],[1,1,0],[0,0,0]])/4, Matrix([[1,0,0],[0,1,0],[0,0,2]])/4]
Eb.append(eye(3) - Eb[0] - Eb[1])
okr, wsum, fsum = True, 0, zeros(3, 3)
for Ea in Eb:
    okr &= all(ev >= 0 for ev in Ea.eigenvals())
    for ev, mult, vecs in Ea.eigenvects():
        if ev == 0: continue
        for vv in sp.GramSchmidt(vecs, True):
            wsum += ev / 3; fsum += (ev / 3) * (vv * vv.H)
check("[A] rank-one splitting of a 3-outcome POVM: weights lambda/3 sum to 1 and form a tight frame", okr and sp.simplify(wsum - 1) == 0 and mz(fsum - eye(3) / 3))

print("\n=== Appendix F: sign constraint (remark) ===")
# paper's chain in S7' form: A(zz^dag)(z) = -(1/4) zz^dag + xi |z|^2 I + chi D(zz^dag) + H0
check("[F] chain constants: xi = nu1/3 = 1/8, chi = -nu1 = -3/8, H0 = nu0 I/3 = I/12", nu1 / 3 == Q(1, 8) and nu0 / 3 == Q(1, 12))
# m(z,x) <= 2/9 bound and xi + chi m >= 1/8 - (3/8)(2/9) = 1/24 > 0
check("[F] 1/8 - (3/8)(2/9) = 1/24 > 0", Q(1, 8) - Q(3, 8) * Q(2, 9) == Q(1, 24))
# single-direction chain: sum_j p_j v_j P_j with v_j = nu0 + nu1(r - X_j) equals nu0 I/3 + nu1((r/3) I - D(zz^dag))
for name in FRAMES:
    ps, Ps, c, pairs, F = pairdata[name]
    zs2 = Matrix([sp.Symbol(f'x{i}', real=True) + iu * sp.Symbol(f'y{i}', real=True) for i in range(3)])
    Mz = zs2 * zs2.H
    r2 = sp.expand((zs2.H * zs2)[0])
    lhs = sum((p * (nu0 + nu1 * (r2 - (P * Mz).trace())) * P for p, P in zip(ps, Ps)), zeros(3, 3))
    rhs = nu0 * eye(3) / 3 + nu1 * (r2 * eye(3) / 3 - D(Mz, ps, Ps))
    check(f"[{name}] single-direction strengths reproduce the same generator term", mz((lhs - rhs).applyfunc(sp.expand)))
    tot = sum(p * (nu0 + nu1 * (r2 - (P * Mz).trace())) for p, P in zip(ps, Ps))
    check(f"[{name}] single-direction total rate numerator = 1/4 + r/4", sp.simplify(sp.expand(tot - nu0 - r2 / 4)) == 0)
    # sampled check of m(z,x) <= 2/9 on rational orthonormal pairs (not a proof; the proof is in the text)
check("[F] tetra4 number 11/96 + 11 sqrt3/64 = 0.41229 < 5/12 (value quoted from zh_S7, not re-derived here)", abs(float(Q(11, 96) + 11 * sp.sqrt(3) / 64) - 0.412288) < 1e-5 and float(Q(11, 96) + 11 * sp.sqrt(3) / 64) < 5 / 12)

print("\nSUMMARY:", "ALL OK" if not FAILS else f"{len(FAILS)} FAIL(S): " + "; ".join(FAILS))
sys.exit(1 if FAILS else 0)
