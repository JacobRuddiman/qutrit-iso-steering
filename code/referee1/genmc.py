# Referee: Monte Carlo test WITHOUT time step of the full generator identity in C^3,
#   E_gamma[f - L f] = sigma(f)      (singular chain, births on the pair planes), and
#   E_gamma[f - L_eps f] = E_gamma[f B_eps]   (my smoothed chain: direction i w/sqrt(|w|^2 + eps^2 v_u), interior births),
# for non-quadratic, phase-sensitive test functions. Own code; derivatives by central differences along the
# tangential and radial directions of each pair normal. Resumable: one json line per (frame, batch).
import numpy as np, json, os, sys
from mkframes import frames
D = os.path.dirname(os.path.abspath(__file__))
KAP, AA, C0 = 0.75, 0.375, 0.25
def setup(phi, p):
    n = len(p); prs = []
    for j in range(n):
        for k in range(j+1, n):
            c = abs(np.vdot(phi[j], phi[k]))**2
            if 1-c < 1e-12: continue
            u = np.cross(phi[j], phi[k]).conj(); u /= np.linalg.norm(u)
            prs.append((j, k, c, 3*p[j]*p[k]*(1-c), u))
    return prs
def mkfuncs(rng):
    k1 = rng.normal(size=3)+1j*rng.normal(size=3); k1 *= 1.5/np.linalg.norm(k1)
    k2 = rng.normal(size=3)+1j*rng.normal(size=3); k2 *= 0.8/np.linalg.norm(k2)
    G = rng.normal(size=(3, 3))+1j*rng.normal(size=(3, 3)); H = G@G.conj().T; H /= np.trace(H).real
    q = lambda z: np.einsum('ni,ij,nj->n', z.conj(), H, z).real
    l1 = lambda z: (z@k1.conj()).real; l2 = lambda z: (z@k2.conj()).real
    return {
     'cos(Re<k1,z>)': lambda z: np.cos(l1(z)),
     'sin(Re<k1,z>)+tanh(Re<k2,z>)': lambda z: np.sin(l1(z))+np.tanh(l2(z)),
     'exp(-q)(1+Re(z1 conj z2))': lambda z: np.exp(-q(z))*(1+(z[:, 0]*z[:, 1].conj()).real),
     '1/(1+q)': lambda z: 1/(1+q(z)),
     'Re(z1^2 conj(z2) z3)/(1+|z|^2)': lambda z: (z[:, 0]**2*z[:, 1].conj()*z[:, 2]).real/(1+np.sum(np.abs(z)**2, axis=1)),
     'q^2 exp(-q/2)': lambda z: q(z)**2*np.exp(-q(z)/2),
     'Re<k1,z> (linear)': lambda z: l1(z),
     '|z|^4 (quartic)': lambda z: np.sum(np.abs(z)**2, axis=1)**2,
    }
def cg(rng, N): return (rng.normal(size=N)+1j*rng.normal(size=N))/np.sqrt(2)
def batch(name, phi, p, seed, N, eps2=0.05):
    rng = np.random.default_rng(seed); prs = setup(phi, p); fs = mkfuncs(np.random.default_rng(99))
    z = (rng.normal(size=(N, 3))+1j*rng.normal(size=(N, 3)))/np.sqrt(2)
    X = np.abs(z@phi.conj().T)**2
    h = 1e-3
    res = {}
    f0 = {k: f(z) for k, f in fs.items()}
    Lf = {k: np.zeros(N) for k in fs}; Lfe = {k: np.zeros(N) for k in fs}; Beps = np.zeros(N)
    for (j, k, c, pi, u) in prs:
        w = z@u.conj(); Xu = np.abs(w)**2; v = C0+AA*(X[:, j]+X[:, k])
        t = 1j*w/np.abs(w)
        zp = z+h*t[:, None]*u[None, :]; zm = z-h*t[:, None]*u[None, :]
        rp = z+h*w[:, None]*u[None, :]; rm = z-h*w[:, None]*u[None, :]
        dl = eps2*v
        Beps += pi*v*dl*(1/(Xu+dl)+1/(Xu+dl)**2)
        for kk, f in fs.items():
            d2 = (f(zp)-2*f0[kk]+f(zm))/h**2; dr = (f(rp)-f(rm))/(2*h)
            Lf[kk] += pi*(v/2*d2-KAP/2*dr); Lfe[kk] += pi*(v*Xu/(Xu+dl)/2*d2-KAP/2*dr)
    # births (independent sample)
    pis = np.array([q[3] for q in prs]); idx = rng.choice(len(prs), size=N, p=pis/pis.sum())
    y = np.zeros((N, 3), complex)
    for qi, (j, k, c, pi, u) in enumerate(prs):
        sel = np.where(idx == qi)[0]; m = len(sel)
        if m == 0: continue
        r2 = rng.random(m); g1 = cg(rng, m); g2 = cg(rng, m)
        R = -np.log(rng.random(m)*rng.random(m)); gb = np.sqrt(R)*np.exp(2j*np.pi*rng.random(m))
        ip = np.vdot(phi[j], phi[k]); e2j = (phi[k]-ip*phi[j])/np.sqrt(1-c); e2k = (phi[j]-np.conj(ip)*phi[k])/np.sqrt(1-c)
        ya = g1[:, None]*phi[j]+g2[:, None]*e2j; yb = gb[:, None]*phi[j]+g2[:, None]*e2j; yc = gb[:, None]*phi[k]+g2[:, None]*e2k
        y[sel] = np.where((r2 < C0)[:, None], ya, np.where((r2 < C0+AA)[:, None], yb, yc))
    for kk, f in fs.items():
        a1 = f0[kk]-Lf[kk]; b1 = f(y); d = a1.mean()-b1.mean(); se = np.sqrt(a1.var()/N+b1.var()/N)
        a2 = f0[kk]-Lfe[kk]-f0[kk]*Beps; 
        res[kk] = [float(a1.mean()), float(b1.mean()), float(d), float(se), float(a2.mean()), float(a2.std()/np.sqrt(N)), float((f0[kk]-Lf[kk]-f0[kk]).mean())]
    res['mass_Beps'] = [float(Beps.mean()), float(Beps.std()/np.sqrt(N))]
    return res
if __name__ == '__main__':
    F = frames(); N = 400000; nb = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    out = D+'/genmc.jsonl'; done = set()
    if os.path.exists(out):
        for l in open(out): r = json.loads(l); done.add((r['frame'], r['batch']))
    for b in range(nb):
        for name in ['split2', 'haar4', 'tetra4', 'ONB', 'haar7', 'SIC9']:
            if (name, b) in done: continue
            phi, p = F[name]; r = batch(name, phi, p, 1000*b+hash(name) % 997 if False else 1000*b+len(name)*7+int(p[0]*1e6) % 89, N)
            open(out, 'a').write(json.dumps({'frame': name, 'batch': b, 'N': N, 'res': r})+'\n')
