# Referee: aggregate tp_sim chunks and test Gaussianity, masses and the iso form.
import numpy as np, glob, sys, os, json
from scipy import stats
D = os.path.dirname(os.path.abspath(__file__))
NB, NPH, NRB = 40, 16, 50
def readframe(name):
    t = open(D+'/frames/%s.txt' % name).read().split('\n')
    n = int(t[0]); p = []; phi = []
    for a in range(n):
        v = list(map(float, t[1+a].split())); p.append(v[0]); phi.append(np.array(v[1::2])+1j*np.array(v[2::2]))
    npb = int(t[1+n]); pr = []
    for a in range(npb):
        v = list(map(float, t[2+n+a].split())); pr.append(np.array(v[0::2])+1j*np.array(v[1::2]))
    nk = int(t[2+n+npb]); ks = []
    for a in range(nk):
        v = list(map(float, t[3+n+npb+a].split())); ks.append(np.array(v[0::2])+1j*np.array(v[1::2]))
    return np.array(p), np.array(phi), np.array(pr), np.array(ks)
def predict(p, phi, hard, KAP=0.75, AA=0.375, C0K=0.25, AK=0.375):
    # own closed-form solve of M_a - L(M_a) = S_a (9x9 complex linear system per label); valid when Z is Gaussian
    n = len(p); P = [np.outer(f, f.conj()) for f in phi]; C0 = 0.25; GP = C0+3*AA
    pairs = []
    for j in range(n):
        for k in range(j+1, n):
            c = abs(np.vdot(phi[j], phi[k]))**2
            if 1-c < 1e-12: continue
            u = np.cross(phi[j], phi[k]).conj(); u /= np.linalg.norm(u)
            pairs.append((j, k, c, 3*p[j]*p[k]*(1-c), np.outer(u, u.conj())))
    def L(M, mass):
        out = np.zeros((3, 3), complex)
        for (j, k, c, pi, Pu) in pairs:
            v = C0K*mass+AK*(np.trace(P[j]@M)+np.trace(P[k]@M))
            out += -KAP/2*pi*(Pu@M+M@Pu)+pi*v*Pu
        return out
    res = []
    for a in range(n):
        S = np.zeros((3, 3), complex)
        for (j, k, c, pi, Pu) in pairs:
            if a not in (j, k): continue
            o = k if j == a else j; Q = np.eye(3)-Pu
            al = 1.0 if hard else np.sqrt(1-c)
            S += pi*(GP/2*Q+al*GP/4*(P[a]-P[o])/np.sqrt(1-c)+AA/2*(P[a]+P[o]-Q))
        A = np.zeros((9, 9), complex)
        const = L(np.zeros((3, 3)), p[a])
        for i in range(9):
            E = np.zeros(9, complex); E[i] = 1; E = E.reshape(3, 3)
            A[:, i] = (E-(L(E, p[a])-const)).reshape(9)
        M = np.linalg.solve(A, (S+const).reshape(9)).reshape(3, 3)
        res.append(M/p[a])
    return res
def agg(pattern):
    files = sorted(glob.glob(pattern)); tot = None
    for fn in files:
        L = open(fn).read().strip().split('\n'); h = L[0].split(); d = {'N': float(h[1]), 'nchunk': 1}
        n = int(h[3]); d['n'] = n; d['sumT'] = float(h[h.index('sumT')+1]); d['nsteps'] = float(h[h.index('nsteps')+1])
        for l in L[1:]:
            w = l.split()
            if w[0] == 'S2': d['S2_'+w[1]] = np.array(w[2:], float)
            elif w[0] == 'probe': d['probe_'+w[1]] = np.array(w[2:], float)
            else: d[w[0]] = np.array(w[1:], float)
        if tot is None: tot = d
        else:
            for k in d:
                if k != 'n': tot[k] = tot[k]+d[k]
    return tot, len(files)
def report(frame, mode, h, out):
    tot, nf = agg(D+'/out/%s_m%d_h%s_c*.txt' % (frame, mode, h))
    if tot is None: return
    p, phi, pr, ks = readframe(frame); n = len(p); N = tot['N']
    R = {'frame': frame, 'mode': mode, 'hmax': h, 'N': N, 'chunks': nf, 'mean_steps': tot['nsteps']/N}
    cnt = tot['cnt']; R['mass_ratio'] = [round(x, 5) for x in (cnt/N/p)]
    R['mass_maxz'] = float(np.max(np.abs((cnt-N*p)/np.sqrt(N*p*(1-p)))))
    # total second moment
    S = np.zeros((3, 3), complex)
    for a in range(n):
        v = tot['S2_%d' % a].reshape(9, 4); S += (v[:, 0]+1j*v[:, 1]).reshape(3, 3)
    R['max|EZZ-I|'] = float(np.abs(S/N-np.eye(3)).max()); R['se_EZZ_diag'] = 1/np.sqrt(N)
    pz = tot['pseudo'].reshape(9, 2); R['max|EZZ^T|'] = float(np.abs(pz/N).max())
    # fourth-moment tensor
    m4 = tot['m4'].reshape(81, 3); tgt = np.zeros(81)
    for a in range(3):
        for b in range(3):
            for c in range(3):
                for d in range(3):
                    tgt[((a*3+b)*3+c)*3+d] = (a == b)*(c == d)+(a == d)*(c == b)
    mre = m4[:, 0]/N; var = m4[:, 2]/N-mre**2; z4 = (mre-tgt)/np.sqrt(np.maximum(var, 1e-12)/N)
    R['m4_maxz_re'] = float(np.abs(z4).max()); R['m4_max|im|'] = float(np.abs(m4[:, 1]/N).max()); R['m4_max_dev'] = float(np.abs(mre-tgt).max())
    R['m4_chi2_over_81'] = float(np.sum(z4**2)/81)
    # |z|^2 histogram
    hR = tot['hR']; chi = np.sum((hR-N/NRB)**2/(N/NRB)); R['r_hist_p'] = float(stats.chi2.sf(chi, NRB-1))
    # probes
    pX = []; pP = []; zs3 = []; zs2 = []
    for a in range(len(pr)):
        v = tot['probe_%d' % a]; s3, s2 = v[0], v[1]; hX = v[2:2+NB]; hP = v[2+NB:]
        pX.append(stats.chi2.sf(np.sum((hX-N/NB)**2/(N/NB)), NB-1)); pP.append(stats.chi2.sf(np.sum((hP-N/NPH)**2/(N/NPH)), NPH-1))
        q3 = 1-np.exp(-1e-3); q2 = 1-np.exp(-1e-2)
        zs3.append((s3-N*q3)/np.sqrt(N*q3)); zs2.append((s2-N*q2)/np.sqrt(N*q2))
    R['probes'] = len(pr); R['probe_X_hist_min_p'] = float(min(pX)); R['probe_phase_min_p'] = float(min(pP))
    R['probe_X_hist_p_frame/normals/random'] = [float(min(pX[:n])), float(min(pX[n:-5])), float(min(pX[-5:]))]
    R['small_X<1e-3_maxz'] = float(np.max(np.abs(zs3))); R['small_X<1e-2_maxz'] = float(np.max(np.abs(zs2)))
    R['fisher_p_X_hists'] = float(stats.chi2.sf(-2*np.sum(np.log(np.maximum(pX, 1e-300))), 2*len(pX)))
    # characteristic function
    cf = tot['cf'].reshape(-1, 4); zc = []
    for a in range(len(ks)):
        k2 = np.vdot(ks[a], ks[a]).real; t = np.exp(-k2/4); mc = cf[a, 0]/N; vc = cf[a, 1]/N-mc**2
        zc.append((mc-t)/np.sqrt(vc/N)); ms = cf[a, 2]/N; zc.append(ms/np.sqrt(cf[a, 3]/N/N))
    R['charfn_maxz'] = float(np.max(np.abs(zc)))
    # conditional second moments
    pred = predict(p, phi, mode == 1) if mode in (0, 1) else None
    own = tot['own'].reshape(n, 2); maxz_iso = 0; maxz_pred = 0; maxdev = 0; chis = []
    ownv = []
    for a in range(n):
        v = tot['S2_%d' % a].reshape(9, 4); ca = cnt[a]
        mean = ((v[:, 0]+1j*v[:, 1])/ca).reshape(3, 3)
        vre = (v[:, 2]/ca-(v[:, 0]/ca)**2).reshape(3, 3); vim = (v[:, 3]/ca-(v[:, 1]/ca)**2).reshape(3, 3)
        T = 7/12*np.eye(3)+5/4*np.outer(phi[a], phi[a].conj())
        zz = []
        for i in range(3):
            for j in range(i, 3):
                zz.append((mean[i, j].real-T[i, j].real)/np.sqrt(vre[i, j]/ca))
                if j > i: zz.append((mean[i, j].imag-T[i, j].imag)/np.sqrt(max(vim[i, j], 1e-12)/ca))
        maxz_iso = max(maxz_iso, np.max(np.abs(zz))); maxdev = max(maxdev, np.abs(mean-T).max()); chis.append(float(np.sum(np.array(zz)**2)))
        if pred is not None:
            zz2 = []
            for i in range(3):
                for j in range(i, 3):
                    zz2.append((mean[i, j].real-pred[a][i, j].real)/np.sqrt(vre[i, j]/ca))
            maxz_pred = max(maxz_pred, np.max(np.abs(zz2)))
        m1 = own[a, 0]/ca; se = np.sqrt((own[a, 1]/ca-m1**2)/ca); ownv.append((round(m1, 5), round((m1-11/6)/se, 2)))
    R['cond_maxz_vs_iso_target'] = float(maxz_iso); R['cond_max_abs_dev_vs_iso'] = float(maxdev); R['cond_chi2_per_label(9 entries)'] = [round(c, 1) for c in chis]
    if pred is not None:
        R['cond_maxz_vs_own_closed_form'] = float(maxz_pred)
        R['closed_form_own_values'] = [round(float(np.vdot(phi[a], pred[a]@phi[a]).real), 5) for a in range(n)]
    R['own(value,z vs 11/6)'] = ownv
    EXA = own[:, 0].sum()/N; var = own[:, 1].sum()/N-EXA**2
    R['E[X_A]'] = float(EXA); R['se'] = float(np.sqrt(var/N)); R['t_hat'] = float((EXA-1)/2); R['t_se'] = float(np.sqrt(var/N)/2); R['z_vs_5/12'] = float((EXA-11/6)/np.sqrt(var/N))
    out.append(R)
    print(json.dumps(R)); sys.stdout.flush()
if __name__ == '__main__':
    out = []
    combos = sorted(set(tuple(os.path.basename(f).rsplit('_c', 1)[0].split('_')) for f in glob.glob(D+'/out/*_c*.txt')))
    for (fr, m, h) in combos: report(fr, int(m[1:]), h[1:], out)
    json.dump(out, open(D+'/sim_summary.json', 'w'), indent=1)
