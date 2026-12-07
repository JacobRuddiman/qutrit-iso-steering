# Independent integrator for the author's DIFFUSION (kappa=3/4, a=3/8, c2=0): symmetric (Strang) splitting over pair normals,
# each single-normal substep solved EXACTLY: X_u(tau) = Xinf + (X_u - Xinf) e^{-pi kap tau}, Xinf = v/kap (v depends only on the in-plane part),
# phase += sqrt(V) N(0,1), V = log(1 + Xinf (e^{pi kap tau} - 1)/X_u)  (V = inf at X_u = 0 -> uniform phase: the entrance law is built in).
# modes: 'ok' | 'stuck' (negative control: particles born at w_u=0 keep w_u=0 under their own kick until moved by other kicks = the naive Ito reading)
import numpy as np, sys, json, os, zlib, time
from pdmp_sim import setup, cg, NB
from det_check import KAP, AA, C0
from scipy import stats
def stats_block(z, lab, p, phi, U, pis, thr):
    N = len(z); n = len(p)
    zz = np.einsum('na,nb->nab', z, z.conj())
    feats = np.concatenate([zz.real.reshape(N, 9), zz.imag.reshape(N, 9)], axis=1)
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
    scal = dict(r2=float((r**2).sum()), r3=float((r**3).sum()), e_r=float(np.exp(-r / 2).sum()),
                small_u=float((Xn < thr).sum()), x2u=float((Xn**2).sum()), prod_fu=float((Xn[:, 0] * Xf[:, 0]).sum()))
    return dict(cnt=cnt.tolist(), s1=s1.tolist(), s2=s2.tolist(), H=H, scal=scal, nu=nu, hthr=thr)
def chunk(S, N, dt, mode, seed):
    phi, p, J, K, cc, pis, U, Tj, Tk = S
    rng = np.random.default_rng(seed)
    u = rng.choice(len(pis), size=N, p=pis / pis.sum())
    comp = rng.random(N); g1 = cg(rng, N); g2 = cg(rng, N)
    big = np.sqrt(rng.gamma(2.0, size=N)) * np.exp(2j * np.pi * rng.random(N))
    z = np.empty((N, 3), complex)
    m0 = comp < C0; m1 = (comp >= C0) & (comp < C0 + AA); m2 = comp >= C0 + AA
    z[m0] = g1[m0, None] * phi[J[u[m0]]] + g2[m0, None] * Tj[u[m0]]
    z[m1] = big[m1, None] * phi[J[u[m1]]] + g2[m1, None] * Tj[u[m1]]
    z[m2] = big[m2, None] * phi[K[u[m2]]] + g2[m2, None] * Tk[u[m2]]
    Xj = abs(np.einsum('na,na->n', phi[J[u]].conj(), z))**2; Xk = abs(np.einsum('na,na->n', phi[K[u]].conj(), z))**2
    al = np.sqrt(1 - cc[u])
    lab = np.where((Xj > Xk) == (rng.random(N) < (1 + al) / 2), J[u], K[u])
    # remove rounding dust so that w_u is exactly the entrance point
    z = z - np.einsum('na,na->n', U[u].conj(), z)[:, None] * U[u]
    T = rng.exponential(size=N)
    act = np.arange(N); npair = len(pis)
    order = list(range(npair)) + list(range(npair - 1, -1, -1))
    while len(act):
        za = z[act]; tau = np.minimum(dt, T[act])
        for q in order:
            w = za @ U[q].conj()
            X = abs(w)**2
            v = C0 + AA * (abs(za @ phi[J[q]].conj())**2 + abs(za @ phi[K[q]].conj())**2)
            Xinf = v / KAP; m = pis[q] * KAP * (tau / 2)
            em = np.expm1(m)
            Xn = Xinf + (X - Xinf) * np.exp(-m)
            with np.errstate(divide='ignore', over='ignore', invalid='ignore'):
                V = np.log1p(Xinf * em / X)
            big_ = ~(V < 400.0)
            th = np.where(big_, 2 * np.pi * rng.random(len(za)), np.sqrt(np.where(big_, 0, V)) * rng.normal(size=len(za)))
            aw = np.sqrt(X)
            ph0 = np.where(aw > 0, w / np.where(aw > 0, aw, 1), 1.0)
            wn = np.sqrt(Xn) * ph0 * np.exp(1j * th)
            if mode == 'stuck': wn = np.where(X < 1e-24, w * np.exp(-m / 2), wn)
            za = za + (wn - w)[:, None] * U[q]
        z[act] = za; T[act] -= tau
        act = act[T[act] > 0]
    out = stats_block(z, lab, p, phi, U, pis, 0.05)
    out.update(N=N, h=0.0, dt=dt, mode=mode, seed=seed)
    return out
if __name__ == '__main__':
    name, dt, mode, nchunks, N = sys.argv[1], float(sys.argv[2]), sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
    fn = 'diff_%s_dt%g_%s.jsonl' % (name, dt, mode)
    done = sum(1 for _ in open(fn)) if os.path.exists(fn) else 0
    S = setup(name)
    for c in range(done, nchunks):
        t0 = time.time()
        seed = zlib.crc32(('D|%s|%g|%s|%d' % (name, dt, mode, c)).encode())
        res = chunk(S, N, dt, mode, seed); res['frame'] = name; res['chunk'] = c; res['sec'] = time.time() - t0
        with open(fn, 'a') as f: f.write(json.dumps(res) + '\n')
        print(name, dt, mode, c, 'sec %.1f' % res['sec'], flush=True)
