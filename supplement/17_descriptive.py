"""Numbers of Secs. II, III and V that describe the samples and the fitted model."""
import json
import numpy as np
import spinladder as S, branches as B, tables as T
s = S.table('stars.tsv'); e, R = s['e'], s['P_orb_d'] / s['P_rot_d']; w = S.window(e, np.log(R)); d = (e >= .18) & (e < .60) & (R > .7) & (R < 3.5)
print('main sample %d binaries, descriptive box %d, likelihood box %d, of these e < 0.60 (Table I) %d; median error of e in the likelihood box %.3f' % (len(s), d.sum(), w.sum(), (w & (e < .60)).sum(), np.median(s['e_err'][w])))
print('most frequent R in the descriptive box, e 0.18-0.365, 0.365-0.492, 0.492-0.60 (bandwidth 0.04):', ' '.join('%.3f' % np.exp(S.mode(np.log(R[d & (e >= a) & (e < b)]), .04)) for a, b in ((.18, .365), (.365, .492), (.492, .60))))
F = json.load(open('branches.json')); C = lambda q, k, x: np.exp(q[k] + q[6 + k] * (x - B.C[k]))
for n in ('both', 'look', 'aside'): q = np.array(F['branches ' + n]['q']); print('fit to %-5s centres at e 0.27, 0.42, 0.50: %.3f %.3f %.3f   slopes d ln R/de %.2f %.2f %.2f   equal weights at e %.3f %.3f   logistic width %.3f   scale of the core %.3f' % (n, C(q, 0, .27), C(q, 1, .42), C(q, 2, .50), *q[6:9], q[3], q[4], np.exp(q[5]), S.tail(q[9:])[0]))
print('constant time lag, d ln R/de at e 0.27, 0.42, 0.54:', ' '.join('%.2f' % ((np.log(S.hut(x + .001)) - np.log(S.hut(x - .001))) / .002) for x in (.27, .42, .54)))
y, h = np.log(R[w]), s['half'][w]; L = lambda m, f, k: B.lnl(m, F[m + ' ' + f]['q'], e[w][k], y[k])
for a, b in (('look', 'aside'), ('aside', 'look')):
    k = h == b; f = lambda m: (lambda v: '%+.1f +- %.1f' % (v.sum(), v.std() * len(v) ** .5))(L('branches', a, k) - L(m, a, k)); print('fitted to %s, scored on %s (%d): over the smooth curve %s, over the constant-weight fit %s' % (a, b, k.sum(), f('smooth'), f('constant')))
p = S.table('main_parents.tsv'); c = lambda a, b: (p['e'] >= a) & (p['e'] < b); print('recovery by the TESS survey within a parallax of 2.05 mas: ' + ', '.join('e %.2f-%.2f %d/%d = %.0f %%' % (a, b, (c(a, b) & (p['rotation_period_in_TARS'] == 1)).sum(), c(a, b).sum(), 100 * p['rotation_period_in_TARS'][c(a, b)].mean()) for a, b in ((.18, .24), (.54, .60))))
f = S.table('stars_full_precision.tsv'); both = dict(zip(f['source_id'], f['in_zenodo_25397634'])); print('in the table doi:10.5281/zenodo.25397634: main sample %d of %d' % (sum(both[i] for i in s['source_id'][w]), w.sum()), end='')
for n in ('fourth', 'fifth'): t = S.table(n + '_targets.tsv'); k = t['in_window'] == 1; print(', %s sample %d of %d' % (n, t['in_zenodo_25397634'][k].sum(), k.sum()), end='')
print(); t = T.fetched('sb9_types.tsv')
if t is None: T.skip('nine stars of type A or B among the 58, six at R near 2, of Sec. V')
else: ab = np.array([v[0] in 'ABO' for v in t['spectral_type']]); print('SB9 systems among the orbits not from Gaia: type A or B %d, in the likelihood box %d, of these with R 1.9-2.1 %d' % (ab.sum(), (ab & S.window(t['e'], np.log(t['R']))).sum(), (ab & (t['R'] > 1.9) & (t['R'] < 2.1)).sum()))
