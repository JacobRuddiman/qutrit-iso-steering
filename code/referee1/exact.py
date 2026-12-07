# Referee: EXACT (sympy, rational / algebraic numbers) check of the moment part of Theorem TP.
# Independent ingredients:
#  (a) plane birth moments from exact integrals over two iid Exp(1) variables in the eigenbasis of P_j - P_k
#      (the author used the Bloch sphere);
#  (b) P_u from the cross product, Q = I - P_u (the author used the bi-affine formula for C_jk);
#  (c) frames with exact entries: ONB, tetra4, Hesse SIC9, P_e+trine, split ONB with rational angle,
#      and Cayley-transform frames over Q(i) with n = 4, 5, 7 and unequal weights, plus a frame with
#      repeated and with orthogonal vectors.
import sympy as sp, sys, json
R = sp.Rational; I = sp.I
x, y = sp.symbols('x y', positive=True)
def Eexp(expr):   # E over iid Exp(1) x,y
    return sp.integrate(sp.integrate(expr*sp.exp(-x-y), (x, 0, sp.oo)), (y, 0, sp.oo))
def Ebig(expr):   # E[expr ; x>y]
    return sp.integrate(sp.integrate(expr*sp.exp(-x-y), (x, y, sp.oo)), (y, 0, sp.oo))
c0, c2, a, kap, al = sp.symbols('c0 c2 a kappa alpha')
dens = c0 + c2*(x+y) + a*(x+y)            # diagonal part of the tilt; the cross part is a*sqrt(c)*2Re(conj(y+) y-)
# label j (= the + eigenvector side when x>y) with prob (1+al)/2 if x>y, (1-al)/2 if x<y
def Elab(expr):
    return (1+al)/2*Ebig(expr) + (1-al)/2*(Eexp(expr)-Ebig(expr))
mass = sp.simplify(Elab(dens))
mpp = sp.simplify(Elab(dens*x)); mmm = sp.simplify(Elab(dens*y))
moff = sp.simplify(Elab(a*x*y))            # coefficient of sqrt(c)*sigma_x: E[a sqrt(c) |y+|^2 |y-|^2 r_j]
print('mass of label j per plane:', sp.factor(mass))
print('++ :', sp.factor(mpp), '  -- :', sp.factor(mmm), '  off (x sqrt c):', sp.factor(moff))
# => moment_j = (mpp+mmm)/2 Q + (mpp-mmm)/2 (P_j-P_k)/sqrt(1-c) + moff (P_j+P_k-Q)
A_Q = sp.simplify((mpp+mmm)/2); A_n = sp.simplify((mpp-mmm)/2); A_e = moff
gp = c0+3*c2+3*a
assert sp.simplify(A_Q-gp/2) == 0 and sp.simplify(A_n-al*gp/4) == 0 and sp.simplify(A_e-a/2) == 0
assert sp.simplify(mass-(c0+2*c2+2*a)/2) == 0
print('plane moments agree with RESULT.md (II): g\'/2 Q + alpha g\'/4 n.sigma + a/2 (P_j+P_k-Q)')

def dag(M): return M.H
def proj(v): return (v*v.H)/((v.H*v)[0, 0])
def _s(e):
    e = sp.expand(e)
    if e.has(sp.sqrt(3)): return sp.simplify(sp.radsimp(sp.simplify(e)))
    re_, im_ = sp.expand(e).as_real_imag()
    return sp.nsimplify(sp.simplify(re_)) + I*sp.nsimplify(sp.simplify(im_))
def simp(M): return M.applyfunc(_s)
def frame_from_rows(rows):
    rows = [sp.Matrix(3, 1, r) for r in rows]
    P = [simp(proj(r)) for r in rows]
    nr = [sp.simplify((r.H*r)[0, 0]) for r in rows]
    return rows, P, nr
def check_frame(name, rows, p, KAP, AA):
    C0 = 1-R(2, 3)*(KAP+AA); C2 = (KAP-2*AA)/3; GP = C0+3*C2+3*AA
    rows, P, nr = frame_from_rows(rows); n = len(rows)
    assert sum(p) == 1
    T = sp.zeros(3, 3)
    for j in range(n): T += p[j]*P[j]
    assert simp(T-sp.eye(3)/3) == sp.zeros(3, 3), name+' not tight'
    c = [[sp.simplify(sp.expand((P[j]*P[k]).trace())) for k in range(n)] for j in range(n)]
    pairs = []; tot = 0
    for j in range(n):
        for k in range(j+1, n):
            if sp.simplify(1-c[j][k]) == 0: continue
            cr = rows[j].cross(rows[k]).conjugate()   # normal: <cr, phi_j> = 0
            assert sp.simplify(sp.expand((cr.H*rows[j])[0, 0])) == 0 and sp.simplify(sp.expand((cr.H*rows[k])[0, 0])) == 0
            Pu = simp(proj(cr)); pi = 3*p[j]*p[k]*(1-c[j][k]); tot += pi
            pairs.append((j, k, pi, Pu))
    assert sp.simplify(tot-1) == 0
    S = sp.zeros(3, 3)
    for (j, k, pi, Pu) in pairs: S += pi*Pu
    assert simp(S-sp.eye(3)/3) == sp.zeros(3, 3)
    # tightness identity sum_k p_k C_jk = (I-P_j)/3 with C_jk = (1-c) P_u from the cross product
    for j0 in range(n):
        S = sp.zeros(3, 3)
        for (j, k, pi, Pu) in pairs:
            if j == j0: S += p[k]*(1-c[j][k])*Pu
            if k == j0: S += p[j]*(1-c[j][k])*Pu
        assert simp(S-(sp.eye(3)-P[j0])/3) == sp.zeros(3, 3), 'tightness identity'
    # generator on second moments, checked on a basis of 3x3 matrices M (linear in M):
    def Lmom(M, mass):   # sum_u [-(kap/2) pi (P_u M + M P_u) + pi (C0 mass + C2 tr M + a (tr P_j M + tr P_k M)) P_u]
        out = sp.zeros(3, 3)
        for (j, k, pi, Pu) in pairs:
            v = C0*mass+C2*M.trace()+AA*((P[j]*M).trace()+(P[k]*M).trace())
            out += -KAP/2*pi*(Pu*M+M*Pu)+pi*v*Pu
        return out
    def Dmap(M):
        out = sp.zeros(3, 3)
        for j in range(n): out += p[j]*P[j]*M*P[j]
        return out
    for i1 in range(3):
        for i2 in range(3):
            M = sp.zeros(3, 3); M[i1, i2] = 1
            lhs = Lmom(M, 0); rhs = -KAP/3*M+(C2+AA)*M.trace()*sp.eye(3)/3-AA*Dmap(M)
            assert simp(lhs-rhs) == sp.zeros(3, 3), 'second-moment generator'
    # interior source: sum_u pi_u (v_u - c2 + kap(1 - X_u)) = 1 as a quadratic form in z (checked on matrix basis)
    for i1 in range(3):
        for i2 in range(3):
            M = sp.zeros(3, 3); M[i1, i2] = 1
            tot = 0
            for (j, k, pi, Pu) in pairs:
                tot += pi*(C2*M.trace()+AA*((P[j]*M).trace()+(P[k]*M).trace())-KAP*(Pu*M).trace())
            assert sp.simplify(sp.expand(tot)) == 0, 'source r-coefficient'
    assert sp.simplify(C0-C2+KAP-1) == 0
    # births with alpha = sqrt(1-c): moment_j = GP/2 Q + GP/4 (P_j-P_k) + AA/2 (P_j+P_k-Q)
    worst = 0
    for a0 in range(n):
        Sa = sp.zeros(3, 3); ma = 0
        for (j, k, pi, Pu) in pairs:
            if a0 not in (j, k): continue
            o = k if j == a0 else j
            Q = sp.eye(3)-Pu
            Sa += pi*(GP/2*Q+GP/4*(P[a0]-P[o])+AA/2*(P[a0]+P[o]-Q)); ma += pi/2
        assert sp.simplify(ma-p[a0]) == 0, 'mass'
        Ma = p[a0]*(R(7, 12)*sp.eye(3)+R(5, 4)*P[a0])
        res = Ma-Lmom(Ma, p[a0])-Sa
        res = simp(res)
        assert res == sp.zeros(3, 3), (name, a0, res)
    print('EXACT OK  %-28s n=%d pairs=%d  kappa=%s a=%s  (tight, pair weights, tightness identity, L(M), source, masses, stationarity = 0 exactly)' % (name, n, len(pairs), KAP, AA))

def cayley_frame(n, seed):
    import random
    rnd = random.Random(seed)
    K = sp.zeros(n, n)
    for i in range(n):
        K[i, i] = I*R(rnd.randint(-3, 3), 4)
        for j in range(i+1, n):
            zz = R(rnd.randint(-4, 4), 5)+I*R(rnd.randint(-4, 4), 5); K[i, j] = zz; K[j, i] = -sp.conjugate(zz)
    U = ((sp.eye(n)-K)*(sp.eye(n)+K).inv()).applyfunc(lambda e: sp.nsimplify(sp.simplify(e)))
    assert (U.H*U-sp.eye(n)).applyfunc(sp.simplify) == sp.zeros(n, n)
    rows = [[sp.conjugate(U[i, 0]), sp.conjugate(U[i, 1]), sp.conjugate(U[i, 2])] for i in range(n)]
    p = [sp.simplify(sum(abs(e)**2 for e in r)/3) for r in rows]
    return rows, p

if __name__ == '__main__':
    w = R(-1, 2)+sp.sqrt(3)*I/2
    F = {}
    F['ONB'] = ([[1, 0, 0], [0, 1, 0], [0, 0, 1]], [R(1, 3)]*3)
    F['tetra4'] = ([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], [R(1, 4)]*4)
    sic = []
    for s in range(3):
        for b in range(3):
            g = [0, w**b, -w**(2*b)]; sic.append(g[-s:]+g[:-s] if s else g)
    F['SIC9 (Hesse)'] = (sic, [R(1, 9)]*9)
    F['P_e+trine'] = ([[0, 0, 1], [1, 0, 0], [R(1, 2), sp.sqrt(3)/2, 0], [R(-1, 2), sp.sqrt(3)/2, 0]], [R(1, 3), R(2, 9), R(2, 9), R(2, 9)])
    for tau, nm in ((R(1, 57), 'split ONB 2.01 deg'), (R(1, 5), 'split ONB 22.6 deg')):
        s = 2*tau/(1+tau**2); c = (1-tau**2)/(1+tau**2); ww = 1/(6*c*c)
        F[nm] = ([[1, 0, 0], [0, 1, 0], [s, 0, c], [-s, 0, c]], [R(1, 3)-2*ww*s*s, R(1, 3), ww, ww])
    # degenerate: ONB with one vector repeated (parallel pair, c = 1) and an orthogonal pair
    F['ONB + repeated vector'] = ([[1, 0, 0], [0, 1, 0], [0, 0, 1], [0, 0, 1]], [R(1, 3), R(1, 3), R(1, 9), R(2, 9)])
    # two ONBs glued (n = 6, many orthogonal pairs, coplanar triples)
    F['two ONBs (real rotation 3-4-5)'] = ([[1, 0, 0], [0, 1, 0], [0, 0, 1], [R(3, 5), R(4, 5), 0], [R(-4, 5), R(3, 5), 0], [0, 0, 1]], [R(1, 12)]*3+[R(1, 4)]*3)
    for n, seed in ((4, 11), (5, 12), (7, 13), (12, 14)):
        F['Cayley Q(i) n=%d' % n] = cayley_frame(n, seed)
    sel = sys.argv[1:]
    for name, (rows, p) in F.items():
        if sel and not any(s in name for s in sel): continue
        check_frame(name, rows, p, R(3, 4), R(3, 8))
        if name in ('tetra4', 'Cayley Q(i) n=4', 'split ONB 2.01 deg'):
            check_frame(name, rows, p, R(1), R(2, 5)); check_frame(name, rows, p, R(12, 11), R(9, 22))
        sys.stdout.flush()
