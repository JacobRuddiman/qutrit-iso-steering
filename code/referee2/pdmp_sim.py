# Exact-in-time simulation (no time step) of the finite-h tangential jump chain.
#   flow  z' = -(kap/6) z ;  jump on pair normal u at rate pi_u v_u(z)/(e^h-1), z -> z +- i sqrt(h) (w_u/|w_u|) u ; kill rate 1
#   births: pair ~ pi, y in plane ~ v * plane Gaussian, X_u ~ Exp(1) | X_u <= h, uniform phase; label by in-plane rule alpha = sqrt(1-c)
# Prediction (exact for every h): Z ~ N_C(0,I), E[ZZ^dag 1_a] = M_a^h (linear solve in det_check.solve).
# modes: 'ok' | 'hard' (alpha=1) | 'rate' (rate 1/h instead of 1/(e^h-1)) | 'plane' (births exactly on the plane, X_u=0)
import numpy as np, sys, json, os, zlib, time
from frames import ALL
from det_check import pair_data, births, solve, KAP, AA, C0
from scipy import stats
NB = 20
def setup(name):
    phi, p = ALL[name]()
    pd = pair_data(phi, p)
    J = np.array([d[0] for d in pd]); K = np.array([d[1] for d in pd]); cc = np.array([d[2] for d in pd]); pis = np.array([d[3] for d in pd])
    U = np.array([d[4] for d in pd])
    # in-plane partner directions
    Tj = phi[K] - np.einsum('ua,ua->u', phi[J].conj(), phi[K])[:, None] * phi[J]; Tj /= np.linalg.norm(Tj, axis=1)[:, None]
    Tk = phi[J] - np.einsum('ua,ua->u', phi[K].conj(), phi[J])[:, None] * phi[K]; Tk /= np.linalg.norm(Tk, axis=1)[:, None]
    return phi, p, J, K, cc, pis, U, Tj, Tk
def cg(rng, n):
    return (rng.normal(size=n) + 1j * rng.normal(size=n)) / np.sqrt(2)
def chunk(S, N, h, mode, seed):
    phi, p, J, K, cc, pis, U, Tj, Tk = S
    rng = np.random.default_rng(seed)
    E = h if mode == 'rate' else np.expm1(h)
    # births
    u = rng.choice(len(pis), size=N, p=pis / pis.sum())
    comp = rng.random(N)
    g1 = cg(rng, N); g2 = cg(rng, N)
    big = np.sqrt(rng.gamma(2.0, size=N)) * np.exp(2j * np.pi * rng.random(N))
    y = np.empty((N, 3), complex)
    m0 = comp < C0; m1 = (comp >= C0) & (comp < C0 + AA); m2 = comp >= C0 + AA
    y[m0] = g1[m0, None] * phi[J[u[m0]]] + g2[m0, None] * Tj[u[m0]]
    y[m1] = big[m1, None] * phi[J[u[m1]]] + g2[m1, None] * Tj[u[m1]]
    y[m2] = big[m2, None] * phi[K[u[m2]]] + g2[m2, None] * Tk[u[m2]]
    Xj = abs(np.einsum('na,na->n', phi[J[u]].conj(), y))**2; Xk = abs(np.einsum('na,na->n', phi[K[u]].conj(), y))**2
    al = np.ones(N) if mode == 'hard' else np.sqrt(1 - cc[u])
    pick_big = rng.random(N) < (1 + al) / 2
    lab = np.where((Xj > Xk) == pick_big, J[u], K[u])
    if mode == 'plane': Xu = np.zeros(N)
    else: Xu = -np.log1p(-rng.random(N) * (-np.expm1(-h)))
    z = y + (np.sqrt(Xu) * np.exp(2j * np.pi * rng.random(N)))[:, None] * U[u]
    T = rng.exponential(size=N)
    act = np.arange(N); njump = 0
    while len(act):
        za = z[act]; r = (abs(za)**2).sum(1); w = E * rng.exponential(size=len(act))
        s = np.zeros(len(act))
        for it in range(60):   # monotone Newton for c0 s + r (1 - e^{-kap s/3}) = w
            g = C0 * s + r * (-np.expm1(-KAP * s / 3)) - w
            s = s - g / (C0 + r * (KAP / 3) * np.exp(-KAP * s / 3))
        done = s >= T[act]
        dt = np.where(done, T[act], s)
        za = za * np.exp(-KAP * dt / 6)[:, None]
        T[act] -= dt
        jm = ~done
        if jm.any():
            zj = za[jm]
            X = abs(zj @ phi.conj().T)**2
            rate = pis[None, :] * (C0 + AA * (X[:, J] + X[:, K]))
            cs = np.cumsum(rate, axis=1)
            uu = (cs < (rng.random(len(zj)) * cs[:, -1])[:, None]).sum(1); uu = np.minimum(uu, len(pis) - 1)
            wu = np.einsum('na,na->n', U[uu].conj(), zj)
            aw = abs(wu)
            ph = np.where(aw > 0, wu / np.where(aw > 0, aw, 1), np.exp(2j * np.pi * rng.random(len(zj))))
            sg = rng.choice([-1.0, 1.0], size=len(zj))
            zj = zj + (1j * sg * np.sqrt(h) * ph)[:, None] * U[uu]
            za[jm] = zj; njump += int(jm.sum())
        z[act] = za
        act = act[jm]
    # statistics
    n = len(p)
    zz = np.einsum('na,nb->nab', z, z.conj())
    feats = np.concatenate([zz.real.reshape(N, 9), zz.imag.reshape(N, 9)], axis=1)   # 18 real features
    s1 = np.zeros((n, 18)); s2 = np.zeros((n, 18)); cnt = np.zeros(n)
    for a in range(n):
        m = lab == a; cnt[a] = m.sum(); s1[a] = feats[m].sum(0); s2[a] = (feats[m]**2).sum(0)
    r = (abs(z)**2).sum(1)
    edges = -np.log1p(-np.arange(1, NB) / NB)
    def hist_exp(x): return np.bincount(np.searchsorted(edges, x), minlength=NB).tolist()
    H = {}
    nu = min(len(pis), 12)
    Xn = abs(z @ U[:nu].conj().T)**2
    for i in range(nu): H['u%d' % i] = hist_exp(Xn[:, i])
    Xf = abs(z @ phi[:min(n, 9)].conj().T)**2
    for i in range(Xf.shape[1]): H['f%d' % i] = hist_exp(Xf[:, i])
    rr = np.random.default_rng(12345); D = rr.normal(size=(4, 3)) + 1j * rr.normal(size=(4, 3)); D /= np.linalg.norm(D, axis=1)[:, None]
    Xd = abs(z @ D.conj().T)**2
    for i in range(4): H['d%d' % i] = hist_exp(Xd[:, i])
    H['r'] = np.bincount(np.searchsorted(stats.gamma.ppf(np.arange(1, NB) / NB, 3), r), minlength=NB).tolist()
    # joint: all three coordinates of a fixed ONB below median / pair products
    scal = dict(r2=float((r**2).sum()), r3=float((r**3).sum()), e_r=float(np.exp(-r / 2).sum()),
                small_u=float((Xn < h).sum()), x2u=float((Xn**2).sum()), prod_fu=float((Xn[:, 0] * Xf[:, 0]).sum()))
    return dict(N=N, h=h, mode=mode, seed=seed, njump=njump, cnt=cnt.tolist(), s1=s1.tolist(), s2=s2.tolist(), H=H, scal=scal, nu=nu)
if __name__ == '__main__':
    name, h, mode, nchunks, N = sys.argv[1], float(sys.argv[2]), sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
    fn = 'sim_%s_h%g_%s.jsonl' % (name, h, mode)
    done = sum(1 for _ in open(fn)) if os.path.exists(fn) else 0
    S = setup(name)
    for c in range(done, nchunks):
        t0 = time.time()
        seed = zlib.crc32(('%s|%g|%s|%d' % (name, h, mode, c)).encode())
        res = chunk(S, N, h, mode, seed); res['frame'] = name; res['chunk'] = c; res['sec'] = time.time() - t0
        with open(fn, 'a') as f: f.write(json.dumps(res) + '\n')
        print(name, h, mode, c, 'sec %.1f' % res['sec'], 'jumps/particle %.2f' % (res['njump'] / N), flush=True)
