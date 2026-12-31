"""Shares of the three groups by eccentricity inside the window (Tables I and III, Fig. 1c) and scores of the frozen descriptions on all samples.  Positions, slopes and widths of the groups are those of the main sample (branches.json, 'branches both'); in every range of e all five fractions are free (inwindow.py).  Share = part of a group among the stars that the mixture assigns to one of the three groups.  Writes shares.json."""
import json, os
import numpy as np
import spinladder as S, branches as B, inwindow as I, tables as T
F = json.load(open('branches.json')); q = F['branches both']['q']; OUT = {}
FINE = ((.18, .24), (.24, .30), (.30, .36), (.36, .42), (.42, .48), (.48, .54), (.54, .60)); WIDE = ((.18, .30), (.30, .42), (.42, .62))
def show(name, e, y, bins, x=None):
    w = S.window(e, y); e, y = e[w], y[w]; x = None if x is None else x[w]; n = len(e); L = {m: B.lnl(m, F[m + ' both']['q'], e, y, x) for m in ('branches', 'constant', 'smooth')}; t = lambda a, b: '%s-%s %+.1f +- %.1f' % (a, b, (L[a] - L[b]).sum(), (L[a] - L[b]).std() * n ** .5)
    print('\n%s: %d stars in the window   %s   %s' % (name, n, t('branches', 'smooth'), t('branches', 'constant'))); r = I.fractions(q, e, y, bins); OUT[name] = [[lo, hi, m, list(map(float, v)), list(map(float, dv)), float(tt), float(dt), float(pre), float(fl)] for lo, hi, m, v, dv, tt, dt, pre, fl in r]
    for lo, hi, m, v, dv, tt, dt, pre, fl in r: print('  e %.2f-%.2f  n %3d   shares inside the window %s   in the groups %.3f +- %.3f (before the cut %.3f)' % (lo, hi, m, '  '.join('%.3f +- %.3f' % u for u in zip(v, dv)), tt, dt, pre))
s = S.table('stars.tsv'); e, y, p = s['e'], np.log(s['P_orb_d'] / s['P_rot_d']), s['P_orb_d']; show('main sample', e, y, FINE)
for h in ('look', 'aside'): show('main sample, half ' + h, e[s['half'] == h], y[s['half'] == h], WIDE)
for a, b in ((6, 9), (9, 13), (13, 20)): k = (p >= a) & (p < b); show('main sample, P_orb %d-%d d' % (a, b), e[k], y[k], WIDE)
for a, b in ((5000, 5200), (5200, 5500), (5500, 5900), (5900, 6900)): k = (s['Teff'] >= a) & (s['Teff'] < b); show('main sample, %d-%d K' % (a, b), e[k], y[k], WIDE)
t = T.fetched('kepler_eclipsing.tsv')
if t is None: T.skip('Kepler eclipsing binaries, row "Kepler eclipses" of Table III')
else: show('Kepler eclipsing binaries', t['e'], np.log(t['P_orb_d'] / t['P_rot_d']), WIDE)
t, full = T.other_orbits(); y3 = np.log(t['P_orb_d'] / t['P_rot_d']); lock = np.isin(t['orbit'], ['TESS-EB', 'TESS-10K']) & (np.abs(y3[:, None] - np.log([1, 2, 3])[None]).min(1) < .01)
if full:
    k = (t['set'] == 'primary') & ~lock; show('other orbits', t['e'][k], y3[k], WIDE); k = t['set'] == 'secondary'; show('Gaia orbits, spins not from TESS', t['e'][k], y3[k], WIDE)
else: T.skip('row "orbits not from Gaia" of Table III, +0.2 +- 3.6 of Sec. V')
t = S.table('fourth_sample.tsv'); y4 = np.log(t['P_orb_d'] / t['P_rot_d']); show('new stars', t['e'], y4, WIDE); k = t['P_orb_d'] < 13; show('new stars, P_orb < 13 d', t['e'][k], y4[k], WIDE)
if os.path.exists('fifth_sample.tsv'):
    t = S.table('fifth_sample.tsv'); x = np.sqrt(np.maximum(t['e_err'] ** 2 - .022 ** 2, 0)); y5 = np.log(t['P_orb_d'] / t['P_rot_d']); p = t['P_orb_d']
    for n, k in (('', p > 0), (', P_orb < 13 d', p < 13), (', P_orb > 13 d', p >= 13), (', light curves fetched after the model was fixed', t['light_curve_fetched_after_seal'] == 1)): show('new stars, second set' + n, t['e'][k], y5[k], WIDE, x[k])
w = S.window(e, y); pre, ins = I.whole(q, e[w], y[w]); print('\nmain sample, whole window: narrow groups %.3f, floor %.3f of the stars inside the window (before the cut %.3f, %.3f)' % (ins[:3].sum(), ins[4], pre[:3].sum(), pre[4]))
json.dump(OUT, open('shares.json', 'w'), indent=1)
R = np.exp(s['P_orb_d'] * 0 + np.log(s['P_orb_d'] / s['P_rot_d'])); k = (e >= .18) & (e < .60) & (R > .7) & (R < 3.5); n = [((R > a) & (R < b) & (e >= c) & (e < d) & k).sum() for a, b, c, d in ((1.02, 1.14, .18, .365), (1.52, 1.72, .365, .492), (2.18, 2.38, .492, .60))]
print('\nstars with 0.18 <= e < 0.60 and 0.7 < R < 3.5: %d; on the group that is most frequent at their e: %s = %d (%.1f %%)' % (k.sum(), ' + '.join(map(str, n)), sum(n), 100 * sum(n) / k.sum()))
