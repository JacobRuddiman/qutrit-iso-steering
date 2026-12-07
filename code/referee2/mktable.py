import json
rows = json.load(open('analysis.json'))
def line(o):
    kind = 'jump chain, exact in time' if o['file'].startswith('sim_') else 'diffusion, splitting ' + o['file'].split('_dt')[1].split('_')[0]
    return '| %s | %s | %s | %s | %.1e | %.2f | %.1f / %d | %.1f | %.1e | %.5f / %.5f | %.2f | %.2g (%d) |' % (
        o['frame'], kind, ('h=%g' % o['h']) if o['file'].startswith('sim_') else 'h=0', o['mode'], o['N'], o['max_absz_vs_Mh'], o['chi2_vs_Mh'], o['dof'],
        o['max_absz_vs_target'], o['max_abs_Etot_minus_I'], o['own_weighted'], o['own_pred_weighted'], o['max_absz_mass'], o['hist_min_p'], o['hist_n'])
hdr = '| frame | process | step | mode | particles | max abs z of entries vs exact prediction | chi2 / dof vs prediction | max abs z vs 5/12 target | max abs(E ZZ^dag - I) | E[X_A] measured / predicted (11/6 = 1.83333 at h = 0) | max abs z of label masses | smallest histogram p (number of histograms) |\n|---|---|---|---|---|---|---|---|---|---|---|---|'
ok = [o for o in rows if o['mode'] == 'ok']; bad = [o for o in rows if o['mode'] != 'ok']
key = lambda o: (not o['file'].startswith('sim_'), -o['h'], o['frame'])
out = 'Main runs (mode ok = the construction):\n\n' + hdr + '\n' + '\n'.join(line(o) for o in sorted(ok, key=key))
out += '\n\nNegative controls (hard = alpha 1; rate = jump rate 1/h instead of 1/(e^h - 1); plane = births exactly on the plane at finite h; stuck = own kick frozen while w_u = 0):\n\n' + hdr + '\n' + '\n'.join(line(o) for o in sorted(bad, key=key))
nh = sum(o['hist_n'] for o in ok); mn = min(o['hist_min_p'] for o in ok)
nz = sum(o['dof'] for o in ok); mz = max(o['max_absz_vs_Mh'] for o in ok)
out += '\n\nOver all main runs: %d histogram tests, smallest p = %.2g (expected smallest about %.2g); %d entry z-scores against the exact prediction, largest %.2f; total particles %.2e.' % (nh, mn, 1 / nh, nz, mz, sum(o['N'] for o in ok))
open('table.md', 'w').write(out); print(out)
