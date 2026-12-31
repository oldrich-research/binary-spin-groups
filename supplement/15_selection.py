"""Is the change of the shares with e made by the selection of stars with a detected rotation period?  Tests that need no cancellation of the detection probability.
A  frozen scores within ranges of orbital period
B  counts in the three ranges of R in adjacent ranges of e, compared only between stars of similar orbital period (0.5 d) and error of e (0.01): Mantel-Haenszel odds ratio; no mixture involved
C  every star weighted with the inverse of the measured recovery (Gaia orbits / stars with a period) in 3 x 3 cells of P_orb and e
D  stress test: recovery that falls with the rotation period, measured on other stars (recovery_k2.tsv and the fetched input/recovery_kepler.tsv for the TESS survey, calibration.tsv for our own rule), built into the normalisation.  In three ranges of P_orb the odds of the groups and the fractions of groups, broad part and floor are refitted to the main sample, once with the trend of the shares with e and once without; all shapes are the same.  Then scored on both sets of new stars."""
import json
import numpy as np
from scipy.optimize import minimize
import spinladder as S, branches as B, tables as T
F = json.load(open('branches.json')); Q = F['branches both']['q']; EB = (.18, .30, .42, .62); PB = (6, 9, 13, 20); WIN = ((1.02, 1.14), (1.52, 1.72), (2.18, 2.38))
def load(f): t = S.table(f); e, y = t['e'], np.log(t['P_orb_d'] / t['P_rot_d']); k = S.window(e, y); return dict(id=t['source_id'][k], e=e[k], y=y[k], P=t['P_orb_d'][k], ee=t['e_err'][k], prot=t['P_rot_d'][k])
SET = {'main sample': load('stars.tsv'), 'new stars, first set': load('fourth_sample.tsv'), 'new stars, second set': load('fifth_sample.tsv')}
extra = lambda n, t: np.sqrt(np.maximum(t['ee'] ** 2 - .022 ** 2, 0)) if 'second' in n else None
def gain(n, t, k=slice(None)): x = extra(n, t); x = None if x is None else x[k]; L = [B.lnl(m, F[m + ' both']['q'], t['e'][k], t['y'][k], x) for m in ('branches', 'smooth', 'constant')]; return L[0] - L[1], L[0] - L[2]
pm = lambda d: '%+.1f +- %.1f' % (d.sum(), d.std() * len(d) ** .5)
print('A  gain of the frozen branches over the smooth curve and over the constant-weight fit')
for n, t in SET.items():
    for a, b in ((6, 9), (9, 13), (13, 20), (6, 13)): k = (t['P'] >= a) & (t['P'] < b); print('   %-22s P_orb %2d-%2d d  n %4d   %s   %s' % (n, a, b, k.sum(), *map(pm, gain(n, t, k))))
print('B  Mantel-Haenszel odds ratio')
for n, t in SET.items():
    R = np.exp(t['y']); tag = np.floor(t['P'] / .5) * 1000 + np.floor(t['ee'] / .01)
    for j in (0, 1):
        lo, hi = ((t['e'] >= EB[i]) & (t['e'] < EB[i + 1]) for i in (j, j + 1)); g, h = (((R > a) & (R < b)) for a, b in (WIN[j], WIN[j + 1])); num = den = N = 0
        for s in np.unique(tag):
            k = tag == s; a, b, c, d = (lo & g & k).sum(), (lo & h & k).sum(), (hi & g & k).sum(), (hi & h & k).sum(); m = a + b + c + d
            if m > 1 and (a + b) * (c + d) * (a + c) * (b + d): num += a * d / m; den += b * c / m; N += m
        print('   %-22s group %d against %d, e %.2f-%.2f against %.2f-%.2f   odds ratio %s   stars that contribute %d' % (n, j + 2, j + 1, *EB[j + 1:j + 3], *EB[j:j + 2], '%.2f' % (num / den) if den else 'infinite', N))
print('C  weights by measured recovery')
for n, par in (('main sample', 'main_parents.tsv'), ('new stars, first set', 'fourth_targets.tsv'), ('new stars, second set', 'fifth_targets.tsv')):
    p, t = S.table(par), SET[n]; k = np.isin(t['id'], p['source_id']); u = {a: v[k] for a, v in t.items()}; seen = np.isin(p['source_id'], p['source_id'][p['rotation_period_in_TARS'] == 1]) if 'main' in n else p['accepted'] == 1; H = lambda z: np.histogram2d(p['P_orb_d'][z], p['e'][z], bins=(PB, EB))[0]; al, se = H(seen >= 0), H(seen); w = (al / se)[np.digitize(u['P'], PB) - 1, np.digitize(u['e'], EB) - 1]; w = w / w.mean(); d = gain(n, u); print('   %-22s n %4d   unweighted %+.1f, %+.1f   weighted %+.1f, %+.1f   recovery at e 0.18-0.30 / 0.42-0.62: P 6-9 d %.2f / %.2f, 13-20 d %.2f / %.2f' % (n, len(w), d[0].sum(), d[1].sum(), (d[0] * w).sum(), (d[1] * w).sum(), *(se / al)[0, [0, 2]], *(se / al)[2, [0, 2]]))
def rate(ref, det): N, M = np.histogram(ref, (0, 5, 9, 13, 1e3))[0], np.histogram(ref[det], (0, 5, 9, 13, 1e3))[0]; print('   recovered for P_rot < 5, 5-9, 9-13, > 13 d: ' + ', '.join('%d/%d' % v for v in zip(M, N))); return M / N
print('D  stress test'); t, u = S.table('recovery_k2.tsv'), T.fetched('recovery_kepler.tsv'); r1 = None
if u is not None: r1 = rate(np.r_[t['P_rot_other_d'], u['P_rot_other_d']], np.r_[t['in_TARS'], u['in_TARS']] == 1)
t = S.table('calibration.tsv'); r2 = rate(t['P_rot_published_d'], (t['power'] > .35) & (t['P_rot_this_work_d'] < 13) & (t['sectors'] >= 2) & (t['sectors_agreeing'] >= .6) & (t['rms'] > 7e-4)); r2 = np.r_[r2[:3], 0]
def comp(t, e, r):                                                      # densities, masses under the recovery r(P_rot), ln odds of the trend
    D, Z, f = B.parts('branches', Q, e, t['y']); h, _, sl, tl = B.split('branches', np.array(Q)); w, W, b, _, _ = S.tail(tl); H = h[:, None] + sl[:, None] * (e[None] - B.C[:, None]); m = (B.shares('branches', Q, e) * H).sum(0)
    if r is not None:
        cdf = lambda x: np.array([S.CDF4((x - H[k]) / w) for k in range(3)] + [S.norm.cdf((x - m - b) / W), (x - S.Y0) / (S.Y1 - S.Y0)]); ed = [np.full(len(e), S.Y0)] + [np.clip(np.log(t['P'] / q), S.Y0, S.Y1) for q in (13, 9, 5)] + [np.full(len(e), S.Y1)]; Z = sum(r[3 - i] * (cdf(ed[i + 1]) - cdf(ed[i])) for i in range(4))
    return D, Z, np.log(f[:3] / f[0])
def val(c, q, trend): D, Z, a = c; s = (a if trend else 0 * a) + np.r_[0, q[:2]][:, None]; G = np.vstack([np.exp(s - S.logsumexp(s, axis=0)), np.full((1, D.shape[1]), np.exp(q[2])), np.full((1, D.shape[1]), np.exp(q[3]))]); return (G * D).sum(0) / (G * Z).sum(0)
def stress(ra, rb):
    out = {n: [] for n in SET}
    for a, b in zip(PB[:-1], PB[1:]):
        c = {n: {k: v[(t['P'] >= a) & (t['P'] < b)] for k, v in t.items()} for n, t in SET.items()}; m = comp(c['main sample'], c['main sample']['e'], ra); q = [min((minimize(lambda v: -np.log(val(m, v, tr)).sum(), s, method='L-BFGS-B', bounds=[(-15, 15)] * 4) for s in ([0, 0, 0, 0], [-1, -1, -.5, -1])), key=lambda o: o.fun).x for tr in (0, 1)]
        for n, t in c.items():
            x = extra(n, t); r = ra if 'main' in n else rb; f = lambda tr: val(comp(t, t['e'], r), q[tr], tr) if x is None else sum(w * val(comp(t, np.clip(t['e'] + u * x, .1, .68), r), q[tr], tr) for u, w in ((-1.732, 1 / 6), (0, 2 / 3), (1.732, 1 / 6))); out[n].append(np.log(f(1)) - np.log(f(0)))
    return '   '.join('%s %s' % (n, pm(np.concatenate(v))) for n, v in out.items())
print('   gain of shares that change with e over shares that do not\n   equal recovery:            ', stress(None, None))
if r1 is None: T.skip('recovery falling with P_rot, +219 +- 21 and 88 % to 25 % of Sec. III, +18.5 +- 7.0 of Sec. V')
else: print('   recovery falling with P_rot:', stress(r1, r2))
