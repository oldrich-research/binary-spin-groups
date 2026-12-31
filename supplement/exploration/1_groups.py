"""Table I: most frequent R in ranges of e; friction needed on each group (Fig. 1c); fit of Eq. (2) to heights and passages."""
import sys; sys.path.insert(0, '.')      # run from the supplement folder: python exploration/1_groups.py
import functools, json
import numpy as np
from scipy.optimize import least_squares
import spinladder as S
S.hansen2 = functools.lru_cache(None)(S.hansen2)

s = S.table('stars.tsv'); e, y = s['e'], np.log(s['P_orb_d'] / s['P_rot_d']); rng = np.random.default_rng(1)
RANGES = {1: (0.95, 1.30, (.10, .15, .20, .25, .30, .35)), 2: (1.42, 1.90, (.33, .37, .41, .45, .49)), 3: (2.00, 2.60, (.46, .50, .54, .58))}
rows = []
for grp, (a, b, ed) in RANGES.items():
    for lo, hi in zip(ed[:-1], ed[1:]):
        v = y[(e >= lo) & (e < hi) & (y > np.log(a)) & (y < np.log(b))]; m = np.exp(S.mode(v)); d = np.exp([S.mode(v[rng.integers(0, len(v), len(v))]) for _ in range(300)]).std()
        rows.append((grp, lo, hi, len(v), m, d)); print('group %d  e %.2f-%.2f  n %3d  R %.3f +- %.3f  constant lag %.2f' % (grp, lo, hi, len(v), m, d, S.hut((lo + hi) / 2)))
print('\nfriction needed by the slow component k = group + 1, all others at constant lag')
for grp, lo, hi, n, m, d in rows:
    yy, D = S.needed((lo + hi) / 2, m, grp + 1); print('group %d  e %.3f  |y| %.3f  -D %.2f  (constant lag %.3f, ratio %.0f)' % (grp, (lo + hi) / 2, -yy, -D, -yy, D / yy))

PASS = ((2, .365, .010), (3, .484, .010))                                # passages from group k-1 to k of the ladder fit (2_fits.py)
def edge(k, p, upper):                                                  # upper or lower end of a branch in e
    g = np.arange(.03, .74, .02); ok = np.array([np.isfinite(S.height(k, x, p)) for x in g])
    if not ok.any(): return .1
    i = np.where(ok)[0][-1 if upper else 0]; a, b = (g[i], g[i] + .02) if upper else (g[i], g[i] - .02)
    for _ in range(8):
        m = (a + b) / 2; a, b = (m, b) if np.isfinite(S.height(k, m, p)) else (a, m)
    return a
HEI = [(g + 1, (lo + hi) / 2, m, d) for g, lo, hi, n, m, d in rows]
out = {}
for rule in ('highest', 'lowest'):
    # highest stable spin: a star changes group where the upper branch begins; lowest: where the lower branch ends
    ps = lambda p: [edge(k + 1, p, False) if rule == 'highest' else edge(k, p, True) for k, _, _ in PASS]
    def res(q, fixed=None):
        p = np.exp(q) if fixed is None else (np.exp(q[0]), fixed, np.exp(q[1])); r = []
        for k, x, m, d in HEI: h = S.height(k, x, p); r.append(((h if np.isfinite(h) else k / 2 * 1.25) - m) / np.hypot(d, .01 * m))
        return np.array(r + [(v - t) / u for v, (_, t, u) in zip(ps(p), PASS)])
    best = min((least_squares(res, np.log(s0), diff_step=.02, max_nfev=80) for s0 in ((30, .27, .09), (50, .33, .08), (12, .25, .06))), key=lambda r: r.cost); p = np.exp(best.x); cov = np.linalg.inv(best.jac.T @ best.jac); er = np.sqrt(np.diag(cov)) * p
    print('\n%s stable spin: Eq. (2) B %.1f  y0 %.3f  g %.3f   penalised loss %.1f for %d values, 3 numbers' % (rule, p[0], p[1], p[2], 2 * best.cost, len(best.fun))); print('  heights', ' '.join('%.3f' % S.height(k, x, p) for k, x, _, _ in HEI)); print('  passages', ' '.join('%.3f' % v for v in ps(p))); out[rule] = dict(p=list(p), er=list(er), chi2=2 * best.cost, n=len(best.fun))
    b3 = min((least_squares(res, np.log(s0), diff_step=.02, max_nfev=80, args=(1 / 3,)) for s0 in ((50, .08), (25, .15))), key=lambda r: r.cost); q = np.exp(b3.x); print('  with y0 = 1/3: B %.1f g %.3f  chi2 %.1f, 2 numbers; heights %s; passages %s' % (*q, 2 * b3.cost, ' '.join('%.3f' % S.height(k, x, (q[0], 1 / 3, q[1])) for k, x, _, _ in HEI), ' '.join('%.3f' % v for v in ps((q[0], 1 / 3, q[1]))))); out[rule + ' third'] = dict(p=[q[0], 1 / 3, q[1]], chi2=2 * b3.cost)
json.dump(dict(rows=rows, **out), open('exploration/groups.json', 'w'))
