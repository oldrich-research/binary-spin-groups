"""Checks added after the analysis (28 December 2026).  Nothing is refitted: the scores are those of the frozen fits in branches.json.
1 The archive's row limit cut one of our queries: what the missing orbits are like, and how the missing binaries of the main sample score.  Tables cut_query.tsv, missed_main.tsv.
2 Orbits without a parallax in the archive.  Table no_parallax.tsv.
3 Binaries that the TESS survey flags for period doubling.  Table tess_sectors.tsv; our proxy for doubling is a reported sector half-period probability of 0.8 or more.
4 Orbits not from Gaia: the seven SB9 systems left out, and the systems without a temperature.  Tables sb9_left_out.tsv, other_orbits_temperature.tsv; needs fetch_tables.py.
usage: python 20_added_checks.py [refit]      refit: fits the three descriptions anew to the main sample with the missing binaries (10 minutes; prints only that)"""
import json, sys
import numpy as np
from scipy.stats import ks_2samp, chi2_contingency
import spinladder as S, branches as B, inwindow as I, tables as T
F = json.load(open('branches.json')); Q = F['branches both']['q']; WIDE = ((.18, .30), (.30, .42), (.42, .62)); FINE = ((.18, .24), (.24, .30), (.30, .36), (.36, .42), (.42, .48), (.48, .54), (.54, .60))
s = S.table('stars.tsv'); e, y = s['e'], np.log(s['P_orb_d'] / s['P_rot_d']); m = S.table('missed_main.tsv'); em, ym = m['e'], np.log(m['P_orb_d'] / m['P_rot_d']); ea, ya = np.r_[e, em], np.r_[y, ym]
def score(name, e, y, bins=()):
    k = S.window(e, y); e, y = e[k], y[k]; L = {a: B.lnl(a, F[a + ' both']['q'], e, y) for a in ('branches', 'smooth', 'constant')}; f = lambda a: (lambda d: '%+.1f +- %.1f' % (d.sum(), d.std() * len(d) ** .5))(L['branches'] - L[a])
    print('%-46s in the box %4d   over the smooth curve %s   over the constant model %s' % (name, len(e), f('smooth'), f('constant')))
    for r in I.fractions(Q, e, y, bins): print('    e %.2f-%.2f  n %3d   shares %s   in the groups %.2f +- %.2f' % (r[0], r[1], r[2], '  '.join('%.2f +- %.2f' % v for v in zip(r[3], r[4])), r[5], r[6]))
def later(): return json.load(open('later_fits.json'))['best of the later search']['constant']['q']
def refit():
    w = S.window(ea, ya); E, Y = ea[w], ya[w]; H = lambda q: '%.3f %.3f %.3f' % tuple(np.exp(q[k] + q[6 + k] * (x - B.C[k])) for k, x in ((0, .27), (1, .42), (2, .50))); new = {}
    for a in ('branches', 'constant'): new[a] = B.fit(a, E, Y, starts=[F[a + ' both']['q']] + [later()] * (a == 'constant'))
    new['smooth'] = min((S.fit('smooth', E, Y, start=v) for v in (F['smooth both']['q'], None)), key=lambda r: r[1] * -1); q = new['branches'][0]
    print('refit to the main sample with the missing binaries, %d in the box' % len(E))
    for n, v in (('frozen fit', np.array(Q)), ('refit', q)): print('%-11s positions at e 0.27, 0.42, 0.50: %s   equal weights at e %.3f %.3f' % (n, H(v), v[3], v[4]))
    print('ln L of the refit above the frozen fit on these binaries: ' + ', '.join('%s %.2f' % (a, new[a][1] - B.lnl(a, F[a + ' both']['q'], E, Y).sum()) for a in new)); d = lambda a: (lambda v: '%+.1f +- %.1f' % (v.sum(), v.std() * len(v) ** .5))(B.lnl('branches', q, E, Y) - B.lnl(a, new[a][0], E, Y)); print('refitted gains: over the smooth curve %s, over the constant model %s' % (d('smooth'), d('constant')))
    for n, v, x, z in (('frozen fit, main sample', Q, e, y), ('frozen fit, with the missing binaries', Q, ea, ya), ('refit, with the missing binaries', q, ea, ya)):
        k = S.window(x, z); print(n)
        for r in I.fractions(v, x[k], z[k], FINE): print('    e %.2f-%.2f  n %3d   shares %s' % (r[0], r[1], r[2], '  '.join('%.3f +- %.3f' % u for u in zip(r[3], r[4]))))
if sys.argv[1:] == ['refit']: refit(); sys.exit()
c = S.table('cut_query.tsv'); r = c['received'] == 1; print('1 orbits of the cut query with the cuts in P_orb, error of e and temperature: received %d, missing %d' % (r.sum(), (~r).sum()))
for n in ('P_orb_d', 'e', 'G', 'parallax_mas', 'Teff', 'dec_deg'): a, b = (v[np.isfinite(v)] for v in (c[n][r], c[n][~r])); print('    %-13s median received %8.3f missing %8.3f   Kolmogorov-Smirnov p %.2g' % (n, np.median(a), np.median(b), ks_2samp(a, b).pvalue))
u = np.unique(c['solution_type']); t = np.array([[(c['solution_type'][k] == v).sum() for v in u] for k in (r, ~r)]); k = t.sum(0) > 20; print('    types %s received %s missing %s   chi-squared p %.2g' % (' '.join(u[k]), t[0][k], t[1][k], chi2_contingency(t[:, k])[1]))
print('  missing binaries that pass all cuts of the main sample: %d' % len(m)); score('  main sample', e, y); score('  the missing binaries', em, ym); score('  main sample and the missing binaries', ea, ya)
q = later(); k = S.window(ea, ya); d = B.lnl('branches', Q, ea[k], ya[k]) - B.lnl('constant', q, ea[k], ya[k]); print('  the same over the constant-weight fit found later (later_fits.json) %+.1f +- %.1f' % (d.sum(), d.std() * len(d) ** .5))
n = S.table('no_parallax.tsv'); print('2 orbits with the cuts in P_orb, error of e and temperature but no parallax: %d' % ((n['P_orb_d'] >= 6) & (n['P_orb_d'] < 20) & (n['e_err'] < .05) & (n['Teff'] >= 5000) & (n['Teff'] < 6900)).sum())
d = S.table('tess_sectors.tsv'); assert (d['source_id'] == s['source_id']).all(); f = d['doubled_flag'] == 1; h = np.array([sum(float(v) >= .8 for v in str(x).split()) for x in d['half_period_probabilities']]); l = np.array([len(str(x).split()) for x in d['half_period_probabilities']]); assert (h == d['sectors_prob_080']).all() and (l == d['sectors']).all(); al = h == l; w = S.window(e, y)
print('3 in the box: flag "doubled" %d (of these %d with a listed sector meeting our criterion), all listed sectors meet it %d' % ((f & w).sum(), (f & w & (h > 0)).sum(), (al & w).sum())); score('  not flagged', e[~f], y[~f], WIDE); score('  flagged for doubling', e[f], y[f], WIDE); score('  all listed probabilities >= 0.80', e[al], y[al], WIDE); score('  all but these', e[~al], y[~al])
o, full = T.other_orbits(); z = T.fetched('sb9_left_out.tsv')
if not full or z is None: T.skip('+7.2 +- 3.1 and -2.0 +- 4.3 with the SB9 systems left out, and 22 of 58 without a temperature, of Sec. V')
else:
    yo = np.log(o['P_orb_d'] / o['P_rot_d']); k = (o['set'] == 'primary') & ~(np.isin(o['orbit'], ['TESS-EB', 'TESS-10K']) & (np.abs(yo[:, None] - np.log([1, 2, 3])[None]).min(1) < .01)); yz = np.log(z['P_orb_d'] / z['P_rot_d']); print('4 SB9 systems left out: %d, in the box %d' % (len(z), S.window(z['e'], yz).sum())); score('  orbits not from Gaia', o['e'][k], yo[k]); score('  with the SB9 systems left out', np.r_[o['e'][k], z['e']], np.r_[yo[k], yz])
    g = {(x['orbit'], x['name']): x['temperature_known'] for x in S.table('other_orbits_temperature.tsv')}; b = k & S.window(o['e'], yo); print('  without a temperature: %d of %d' % (sum(g[x['orbit'], x['name']] == 0 for x in o[b]), b.sum()))
