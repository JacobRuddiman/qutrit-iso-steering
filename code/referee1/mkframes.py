# Referee's own frame generator (definitions re-typed, not imported). Writes frames/<name>.txt for tp_sim.
import numpy as np, os, sys
D = os.path.dirname(os.path.abspath(__file__))
def tight(phi, p):
    S = sum(pj*np.outer(f, f.conj()) for pj, f in zip(p, phi))
    return abs(sum(p)-1) < 1e-12 and np.abs(S-np.eye(3)/3).max() < 1e-12
def haar(n, seed):
    rng = np.random.default_rng(seed)
    G = (rng.normal(size=(n, n))+1j*rng.normal(size=(n, n)))
    Q, R = np.linalg.qr(G)
    r = Q[:, :3]                     # rows r_a, sum_a r_a^dag r_a = I  ->  vectors conj(r_a)
    v = r.conj(); nr = np.linalg.norm(v, axis=1)
    return v/nr[:, None], nr**2/3
def frames():
    F = {}
    F['ONB'] = (np.eye(3, dtype=complex), np.ones(3)/3)
    F['tetra4'] = (np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]], dtype=complex)/np.sqrt(3), np.ones(4)/4)
    w = np.exp(2j*np.pi/3); f0 = np.array([0,1,-1], dtype=complex)/np.sqrt(2)
    sic = []
    for a in range(3):
        for b in range(3):
            g = f0*np.array([1, w**b, w**(2*b)]); sic.append(np.roll(g, a))
    F['SIC9'] = (np.array(sic), np.ones(9)/9)
    d = np.deg2rad(2.0); c, s = np.cos(d), np.sin(d); ww = 1/(6*c*c)
    F['split2'] = (np.array([[1,0,0],[0,1,0],[s,0,c],[-s,0,c]], dtype=complex), np.array([1/3-2*ww*s*s, 1/3, ww, ww]))
    F['haar4'] = haar(4, 777004)
    F['haar7'] = haar(7, 777007)
    return F
if __name__ == '__main__':
    os.makedirs(D+'/frames', exist_ok=True)
    rng = np.random.default_rng(4242)
    for name, (phi, p) in frames().items():
        assert tight(phi, p), name
        n = len(p)
        probes = [phi[a] for a in range(n)]
        for j in range(n):
            for k in range(j+1, n):
                c = abs(np.vdot(phi[j], phi[k]))**2
                if 1-c < 1e-12: continue
                u = np.cross(phi[j], phi[k]).conj(); probes.append(u/np.linalg.norm(u))
        for _ in range(5):
            g = rng.normal(size=3)+1j*rng.normal(size=3); probes.append(g/np.linalg.norm(g))
        ks = []
        for kk in (1.0, 2.0, 3.0):
            for _ in range(3):
                g = rng.normal(size=3)+1j*rng.normal(size=3); ks.append(kk*g/np.linalg.norm(g))
        ks.append(2.0*phi[0]); ks.append(2.0*probes[n])
        with open(D+'/frames/%s.txt' % name, 'w') as f:
            f.write('%d\n' % n)
            for a in range(n):
                f.write('%.17g ' % p[a]+' '.join('%.17g %.17g' % (x.real, x.imag) for x in phi[a])+'\n')
            f.write('%d\n' % len(probes))
            for v in probes: f.write(' '.join('%.17g %.17g' % (x.real, x.imag) for x in v)+'\n')
            f.write('%d\n' % len(ks))
            for v in ks: f.write(' '.join('%.17g %.17g' % (x.real, x.imag) for x in v)+'\n')
        print(name, n, len(probes), len(ks))
