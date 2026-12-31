"""The test of the second set of new stars, run from the shipped table instead of the light curves.  Model, alternatives (branches.json), modules (branches.py, spinladder.py), acceptance rule, treatment of the error of e and limits are those fixed on 27 December 2026, 02:57 UT, before the rotation periods were measured.
Demanded: branches - smooth >= +4; branches - constant weights >= +4; share of group 1 at e 0.18-0.30 above that at 0.42-0.62 by more than two standard errors; at least 120 stars.  As fixed, the shares are the fractions before the cut (branches.binned)."""
import json
import numpy as np
import spinladder as S, branches as B
F = json.load(open('branches.json')); t = S.table('fifth_targets.tsv'); P = t['P_rot_d']; ok = np.isfinite(P) & (t['power'] > .35) & (P < 13) & (t['n_sectors'] >= 2) & (t['sectors_agreeing'] >= .6) & (t['rms'] > 7e-4)
e, y, x, p = (v[ok] for v in (t['e'], np.log(t['P_orb_d'] / P), np.sqrt(np.maximum(t['e_err'] ** 2 - .022 ** 2, 0)), t['P_orb_d'])); w = S.window(e, y); late = t['light_curve_fetched_after_seal'][ok] == 1
print('orbits for which a period was sought %d, usable light curves %d, accepted periods %d, in the window %d' % (len(P), np.isfinite(P).sum(), ok.sum(), w.sum()))
def score(k): L = [B.lnl(m, F[m + ' both']['q'], e[k], y[k], x[k]) for m in ('branches', 'smooth', 'constant')]; f = lambda d: '%+.1f +- %.1f' % (d.sum(), d.std() * len(d) ** .5); return 'n %3d   branches - smooth %s   branches - constant %s' % (k.sum(), f(L[0] - L[1]), f(L[0] - L[2]))
for n, k in (('all', w), ('P_orb < 13 d', w & (p < 13)), ('P_orb > 13 d', w & (p >= 13)), ('light curves fetched after 02:57 UT', w & late), ('e 0.42-0.62', w & (e >= .42))): print('%-36s' % n, score(k))
s = B.binned(F['branches both']['q'], e[w], y[w], ((.18, .30), (.30, .42), (.42, .62))); d, u = s[0][3][0] - s[2][3][0], np.hypot(s[0][4][0], s[2][4][0]); print('share of group 1 falls by %.2f +- %.2f = %.1f standard errors' % (d, u, d / u))
k = w & (e >= .42); g = np.linspace(S.Y0, S.Y1, 2001); a = np.zeros(k.sum())
for i, (ei, xi) in enumerate(zip(e[k], x[k])): r = np.exp(B.lnl('branches', F['branches both']['q'], np.full(2001, ei), g, np.full(2001, xi))); a[i] = r[g > np.log(2.10)].sum() / r.sum()
print('not part of the test: at e 0.42-0.62, stars with R > 2.10: %d of %d, expected by the frozen model %.1f +- %.1f' % ((y[k] > np.log(2.10)).sum(), k.sum(), a.sum(), np.sqrt((a * (1 - a)).sum())))
