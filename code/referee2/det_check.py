# Deterministic check of masses / birth moments / stationarity solve, own code.
# Births integrated by direct quadrature over y in the pair plane (C^2 coordinates), no Bloch algebra used for the integrand.
import numpy as np, sys, json
from frames import ALL, check_tight
KAP, AA, C0 = 0.75, 0.375, 0.25
def pair_data(phi, p):
    n = len(p); out = []
    for j in range(n):
        for k in range(j + 1, n):
            c = abs(np.vdot(phi[j], phi[k]))**2
            if 1 - c < 1e-300: continue
            Pj = np.outer(phi[j], phi[j].conj()); Pk = np.outer(phi[k], phi[k].conj())
            ev, U = np.linalg.eigh(Pj - Pk)       # eigenvalues -s, 0, +s
            fm, u, fp = U[:, 0], U[:, 1], U[:, 2]
            out.append((j, k, c, 3 * p[j] * p[k] * (1 - c), u, fp, fm))
    return out
def quad_nodes():
    xr, wr = np.polynomial.laguerre.laggauss(6)          # weight e^{-R}; plane Gaussian radial density is R e^{-R}
    xg, wg = np.polynomial.legendre.leggauss(6)
    mu = np.concatenate([(xg + 1) / 2, (xg - 1) / 2]); wmu = np.concatenate([wg, wg]) / 4   # d(mu)/2 on [-1,1], split at 0
    nph = 12; ph = 2 * np.pi * (np.arange(nph) + 0.37) / nph; wph = np.ones(nph) / nph
    R, MU, PH = np.meshgrid(xr, mu, ph, indexing='ij')
    W = (wr * xr)[:, None, None] * wmu[None, :, None] * wph[None, None, :]
    return R.ravel(), MU.ravel(), PH.ravel(), W.ravel()
QN = quad_nodes()
def births(phi, p, alpha_fun=lambda c: np.sqrt(1 - c)):
    n = len(p); S = np.zeros((n, 3, 3), complex); mass = np.zeros(n); tot = 0
    R, MU, PH, W = QN
    for (j, k, c, pi, u, fp, fm) in pair_data(phi, p):
        # y = sqrt(R) ( cos(th/2) f+ + e^{i ph} sin(th/2) f- ), mu = cos th : uniform on S^3 x radial
        y = np.sqrt(R)[:, None] * (np.sqrt((1 + MU) / 2)[:, None] * fp[None, :] + (np.exp(1j * PH) * np.sqrt((1 - MU) / 2))[:, None] * fm[None, :])
        Xj = abs(y @ phi[j].conj())**2; Xk = abs(y @ phi[k].conj())**2
        dens = C0 + AA * (Xj + Xk)
        al = alpha_fun(c)
        rj = (1 + al * np.sign(Xj - Xk)) / 2
        yy = np.einsum('qa,qb->qab', y, y.conj())
        wj = W * dens * rj; wk = W * dens * (1 - rj)
        mass[j] += pi * wj.sum(); mass[k] += pi * wk.sum(); tot += pi * (W * dens).sum()
        S[j] += pi * np.einsum('q,qab->ab', wj, yy); S[k] += pi * np.einsum('q,qab->ab', wk, yy)
    return S, mass, tot
def solve(phi, p, S, h=0.0):
    # (1+kap/3) M + a_h D(M) - (c0_h p_a + a_h tr M) I/3 = S_a^h
    n = len(p); eta = 1.0 if h == 0 else h / np.expm1(h); eh = 1 - eta
    P = np.einsum('ja,jb->jab', phi, phi.conj())
    I = np.eye(3)
    T = np.zeros((9, 9), complex)
    for i in range(9):
        E = np.zeros(9, complex); E[i] = 1; E = E.reshape(3, 3)
        D = np.einsum('j,jab,bc,jcd->ad', p, P, E, P)
        T[:, i] = ((1 + KAP / 3) * E + AA * eta * D - AA * eta * np.trace(E) * I / 3).ravel()
    M = np.zeros_like(S)
    for a in range(n):
        rhs = S[a] + p[a] * (eh / 2) * (I - P[a]) + C0 * eta * p[a] * I / 3
        M[a] = np.linalg.solve(T, rhs.ravel()).reshape(3, 3)
    return M, P
def target(p, P):
    return p[:, None, None] * (7 / 12 * np.eye(3)[None] + 1.25 * P)
def run(name, verbose=True):
    phi, p = ALL[name](); n = len(p)
    pd = pair_data(phi, p)
    pis = np.array([d[3] for d in pd]); 
    Pu = np.array([np.outer(d[4], d[4].conj()) for d in pd])
    e1 = abs(pis.sum() - 1); e2 = abs(np.einsum('u,uab->ab', pis, Pu) - np.eye(3) / 3).max()
    # normals orthogonal to both vectors
    e3 = max(max(abs(np.vdot(d[4], phi[d[0]])), abs(np.vdot(d[4], phi[d[1]]))) for d in pd)
    # total rate identity at random z
    rng = np.random.default_rng(0); z = rng.normal(size=3) + 1j * rng.normal(size=3)
    X = abs(phi.conj() @ z)**2
    tot = sum(d[3] * (C0 + AA * (X[d[0]] + X[d[1]])) for d in pd); e4 = abs(tot - (C0 + 2 * AA / 3 * np.vdot(z, z).real))
    S, mass, totm = births(phi, p)
    M, P = solve(phi, p, S)
    tg = target(p, P)
    res = dict(frame=name, n=n, npairs=len(pd), min_p=float(p.min()), max_c=float(max(d[2] for d in pd)),
               err_sum_pi=float(e1), err_sum_piPu=float(e2), err_orth=float(e3), err_rate=float(e4),
               err_totmass=float(abs(totm - 1)), err_mass_rel=float(abs(mass / p - 1).max()),
               err_M_rel=float((abs(M - tg).max(axis=(1, 2)) / p).max()),
               sumM_minus_I=float(abs(M.sum(0) - np.eye(3)).max()))
    # finite h: deviation from the target (max over labels of ||M_a^h/p_a - target|| ) and Gaussian consistency sum_a M_a = I
    for h in (0.5, 0.1, 0.01, 0.001):
        Mh, _ = solve(phi, p, S, h)
        res['dev_h%g' % h] = float((abs(Mh - tg).max(axis=(1, 2)) / p).max())
        res['sumI_h%g' % h] = float(abs(Mh.sum(0) - np.eye(3)).max())
        res['tr_h%g' % h] = float(abs(np.trace(Mh, axis1=1, axis2=2).real / p - 3).max())
    # negative control: hard rule alpha = 1
    S2, mass2, _ = births(phi, p, lambda c: 1.0)
    M2, _ = solve(phi, p, S2)
    res['CONTROL_hard_err_M_rel'] = float((abs(M2 - tg).max(axis=(1, 2)) / p).max())
    return res
if __name__ == '__main__':
    names = sys.argv[1:] or list(ALL)
    with open('det_check.jsonl', 'a') as f:
        for nm in names:
            r = run(nm); f.write(json.dumps(r) + '\n'); f.flush()
            print(nm, 'n=%d pairs=%d minp=%.1e maxc=%.12f' % (r['n'], r['npairs'], r['min_p'], r['max_c']))
            print('   id errs: sum_pi %.1e piPu %.1e orth %.1e rate %.1e totmass %.1e | mass_rel %.1e  M_rel %.1e  sumM-I %.1e' % (r['err_sum_pi'], r['err_sum_piPu'], r['err_orth'], r['err_rate'], r['err_totmass'], r['err_mass_rel'], r['err_M_rel'], r['sumM_minus_I']))
            print('   finite h dev from target: ' + ' '.join('h=%g: %.2e (sumI %.0e, tr %.0e)' % (h, r['dev_h%g' % h], r['sumI_h%g' % h], r['tr_h%g' % h]) for h in (0.5, 0.1, 0.01, 0.001)) + ' | control(hard) %.2e' % r['CONTROL_hard_err_M_rel'])
