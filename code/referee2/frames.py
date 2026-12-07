import numpy as np
def from_isometry(V):
    # V: n x 3 with orthonormal columns. rows r_j: sum r_j^dag r_j = I
    nrm2 = (abs(V)**2).sum(1)
    keep = nrm2 > 1e-300
    V = V[keep]; nrm2 = nrm2[keep]
    phi = V.conj() / np.sqrt(nrm2)[:, None]
    return phi, nrm2 / 3.0
def whiten(vecs, w):
    # arbitrary vectors + weights -> tight frame via S^{-1/2}
    vecs = np.asarray(vecs, complex); w = np.asarray(w, float)
    S = np.einsum('j,ja,jb->ab', w, vecs, vecs.conj())
    ev, U = np.linalg.eigh(S)
    Sm = (U * ev**-0.5) @ U.conj().T
    v2 = vecs @ Sm.T
    n2 = (abs(v2)**2).sum(1)
    phi = v2 / np.sqrt(n2)[:, None]
    p = w * n2; p = p / p.sum()
    return phi, p
def check_tight(phi, p):
    S = np.einsum('j,ja,jb->ab', p, phi, phi.conj())
    return abs(S - np.eye(3) / 3).max(), abs(p.sum() - 1)
def onb():
    return np.eye(3, dtype=complex), np.ones(3) / 3
def tetra4():
    v = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], complex) / np.sqrt(3)
    return v, np.ones(4) / 4
def sic9():
    om = np.exp(2j * np.pi / 3)
    f = np.array([0, 1, -1], complex) / np.sqrt(2)
    X = np.roll(np.eye(3), 1, axis=0); Z = np.diag([1, om, om**2])
    vs = [np.linalg.matrix_power(X, a) @ np.linalg.matrix_power(Z, b) @ f for a in range(3) for b in range(3)]
    return np.array(vs), np.ones(9) / 9
def mub12():
    om = np.exp(2j * np.pi / 3)
    B = [np.eye(3, dtype=complex)]
    for k in range(3):
        B.append(np.array([[om**(k * j * j + j * l) for j in range(3)] for l in range(3)]) / np.sqrt(3))
    return np.vstack(B), np.ones(12) / 12
def ico6():
    g = (1 + 5**0.5) / 2
    v = np.array([[0, 1, g], [0, 1, -g], [1, g, 0], [1, -g, 0], [g, 0, 1], [-g, 0, 1]], complex)
    v /= np.sqrt(1 + g * g)
    return v, np.ones(6) / 6
def split_onb(deg):
    # e1 ; e2 split into two vectors at full angle `deg` in the (e2,e3) plane ; e3 with reduced weight
    th = np.deg2rad(deg) / 2
    v = np.array([[1, 0, 0], [0, np.cos(th), np.sin(th)], [0, np.cos(th), -np.sin(th)], [0, 0, 1]], complex)
    w = 1 / (6 * np.cos(th)**2)
    p = np.array([1 / 3, w, w, (1 - np.tan(th)**2) / 3])
    return v, p
def pe_trine():
    v = [[1, 0, 0]] + [[0, np.cos(2 * np.pi * k / 3), np.sin(2 * np.pi * k / 3)] for k in range(3)]
    return np.array(v, complex), np.array([1 / 3, 2 / 9, 2 / 9, 2 / 9])
def haar(n, seed):
    rng = np.random.default_rng(seed)
    A = rng.normal(size=(n, 3)) + 1j * rng.normal(size=(n, 3))
    Q, _ = np.linalg.qr(A)
    return from_isometry(Q)
def unequal(n, seed, decades=6):
    rng = np.random.default_rng(seed)
    A = (rng.normal(size=(n, 3)) + 1j * rng.normal(size=(n, 3))) * (10.0**(-decades * rng.random(n)))[:, None]
    A[:3] += np.eye(3)
    Q, _ = np.linalg.qr(A)
    return from_isometry(Q)
def clusters(m, spread, seed):
    # three clusters of m near-parallel complex vectors each, then whitened
    rng = np.random.default_rng(seed)
    U, _ = np.linalg.qr(rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))
    vs = []
    for c in range(3):
        for i in range(m):
            vs.append(U[c] + spread * (rng.normal(size=3) + 1j * rng.normal(size=3)))
    return whiten(vs, rng.random(3 * m) + 0.1)
def one_cluster(m, spread, seed):
    # ALL but two vectors nearly parallel (worst conditioning), whitened
    rng = np.random.default_rng(seed)
    vs = [np.array([1, 0, 0]) + spread * (rng.normal(size=3) + 1j * rng.normal(size=3)) for i in range(m)]
    vs += [rng.normal(size=3) + 1j * rng.normal(size=3) for i in range(3)]
    return whiten(vs, np.ones(m + 3))
def onb_union(k, seed):
    rng = np.random.default_rng(seed)
    vs = []; ws = []
    w = rng.random(k) + 0.05; w /= w.sum()
    for i in range(k):
        U, _ = np.linalg.qr(rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))
        vs += list(U.T); ws += [w[i] / 3] * 3
    return np.array(vs), np.array(ws)
def duplicated():
    # ONB with e1 listed twice (c=1 pair) plus tetra mixed in
    v1, p1 = onb(); v2, p2 = tetra4()
    v = np.vstack([v1[:1], v1, v2]); p = np.concatenate([[0.1 * 0.5], [p1[0] * 0.5 - 0.05, p1[1] * 0.5, p1[2] * 0.5], p2 * 0.5])
    return v, p
ALL = {
 'ONB': onb, 'tetra4': tetra4, 'SIC9': sic9, 'MUB12': mub12, 'ico6': ico6, 'PeTrine': pe_trine,
 'split1deg': lambda: split_onb(1.0), 'split0.01deg': lambda: split_onb(0.01), 'split40deg': lambda: split_onb(40.0),
 'haar6_s11': lambda: haar(6, 11), 'haar4_s3': lambda: haar(4, 3), 'haar5_s5': lambda: haar(5, 5), 'haar40_s7': lambda: haar(40, 7),
 'haar150_s8': lambda: haar(150, 8),
 'unequal8': lambda: unequal(8, 1), 'unequal20_12dec': lambda: unequal(20, 2, 12),
 'clusters3x4_1e-3': lambda: clusters(4, 1e-3, 3), 'clusters3x6_1e-6': lambda: clusters(6, 1e-6, 4),
 'onecluster10_1e-4': lambda: one_cluster(10, 1e-4, 5),
 'onbunion5': lambda: onb_union(5, 6), 'MUB+SIC': lambda: (np.vstack([mub12()[0], sic9()[0]]), np.concatenate([mub12()[1] * 0.3, sic9()[1] * 0.7])),
 'duplicated': duplicated,
}
if __name__ == '__main__':
    for k, f in ALL.items():
        phi, p = f(); print(k, len(p), check_tight(phi, p), p.min())
