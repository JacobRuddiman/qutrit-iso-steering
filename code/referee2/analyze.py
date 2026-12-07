import numpy as np, json, glob, sys
from scipy import stats
from frames import ALL
from det_check import births, solve, target
IDX = [(0,0,'re'),(1,1,'re'),(2,2,'re'),(0,1,'re'),(0,2,'re'),(1,2,'re'),(0,1,'im'),(0,2,'im'),(1,2,'im')]
def analyze(fn):
    recs = [json.loads(l) for l in open(fn)]
    if not recs: return None
    name, h, mode = recs[0]['frame'], recs[0]['h'], recs[0]['mode']
    phi, p = ALL[name](); n = len(p)
    N = sum(r['N'] for r in recs)
    s1 = sum(np.array(r['s1']) for r in recs); s2 = sum(np.array(r['s2']) for r in recs); cnt = sum(np.array(r['cnt']) for r in recs)
    S, _, _ = births(phi, p)
    Mh, P = solve(phi, p, S, h); tg = target(p, P)
    mean = s1 / N; se = np.sqrt(np.maximum(s2 / N - mean**2, 1e-300) / N)
    def zs(M):
        z = []
        for a in range(n):
            if cnt[a] < 100: continue   # labels too rare to test (p_a tiny): no samples
            for (i, j, part) in IDX:
                k = i * 3 + j + (0 if part == 're' else 9)
                pred = M[a, i, j].real if part == 're' else M[a, i, j].imag
                z.append((mean[a, k] - pred) / se[a, k])
        return np.array(z)
    zh = zs(Mh); zt = zs(tg)
    # own value and implied t per label: own = <phi_a|E[ZZ^dag 1_a]|phi_a>/p_a ; target 11/6
    Mest = (mean[:, :9] + 1j * mean[:, 9:]).reshape(n, 3, 3)
    own = np.einsum('ja,jab,jb->j', phi.conj(), Mest, phi).real / p
    ownpred = np.einsum('ja,jab,jb->j', phi.conj(), Mh, phi).real / p
    Etot = Mest.sum(0)
    # masses
    zmass = (cnt / N - p) / np.sqrt(p * (1 - p) / N)
    # histograms
    pv = {}
    for key in recs[0]['H']:
        Hs = sum(np.array(r['H'][key]) for r in recs)
        pv[key] = stats.chisquare(Hs).pvalue
    pvals = np.array(list(pv.values()))
    sc = {k: sum(r['scal'][k] for r in recs) / N for k in recs[0]['scal']}
    nu = recs[0]['nu']
    out = dict(file=fn, frame=name, h=h, mode=mode, N=N, n=n,
        max_absz_vs_Mh=float(abs(zh).max()), chi2_vs_Mh=float((zh**2).sum()), dof=len(zh), labels_skipped=int((cnt < 100).sum()), p_chi2_vs_Mh=float(stats.chi2.sf((zh**2).sum(), len(zh))),
        max_absz_vs_target=float(abs(zt).max()), chi2_vs_target=float((zt**2).sum()), 
        max_abs_Etot_minus_I=float(abs(Etot - np.eye(3)).max()),
        own_weighted=float((own * p).sum()), own_pred_weighted=float((ownpred * p).sum()), own_min=float(own.min()), own_max=float(own.max()),
        max_absz_mass=float(abs(zmass).max()),
        hist_min_p=float(pvals.min()), hist_n=len(pvals), hist_min_key=min(pv, key=pv.get), hist_p_below=int((pvals < 1e-3).sum()),
        r2=sc['r2'], r3=sc['r3'], e_r=sc['e_r'] / (8 / 27), small_u=sc['small_u'] / nu / (-np.expm1(-recs[0].get('hthr', h))), x2u=sc['x2u'] / nu / 2, prod_fu=sc['prod_fu'])
    return out
if __name__ == '__main__':
    rows = []
    for fn in sorted(glob.glob('sim_*.jsonl')) + sorted(glob.glob('diff_*.jsonl')):
        o = analyze(fn)
        if o is None: continue
        rows.append(o)
        print('%-34s h=%-5g %-5s N=%.1e | vs M^h: max|z| %.2f chi2 %.1f/%d p=%.3g | vs iso target: max|z| %.1f chi2 %.0f | |Ezz-I| %.1e | own %.5f (pred %.5f; 11/6=1.83333) [%.4f,%.4f] | mass max|z| %.2f | hist: min p %.2g (%s; %d tests; %d below 1e-3) | Er2/12 %.5f Er3/60 %.5f Ee^(-r/2) ratio %.5f P(Xu<h) ratio %.5f EXu2/2 %.5f E[XuXf] %.5f'
              % (o['file'][:-6], o['h'], o['mode'], o['N'], o['max_absz_vs_Mh'], o['chi2_vs_Mh'], o['dof'], o['p_chi2_vs_Mh'], o['max_absz_vs_target'], o['chi2_vs_target'], o['max_abs_Etot_minus_I'],
                 o['own_weighted'], o['own_pred_weighted'], o['own_min'], o['own_max'], o['max_absz_mass'], o['hist_min_p'], o['hist_min_key'], o['hist_n'], o["hist_p_below"],
                 o['r2'] / 12, o['r3'] / 60, o['e_r'], o['small_u'], o['x2u'], o['prod_fu']))
    json.dump(rows, open('analysis.json', 'w'), indent=1)
