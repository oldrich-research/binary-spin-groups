"""The simplest friction law with a maximum: linear up to |y| = x0, falling as a power p beyond, the same on both sides of rest, plus a share c of constant lag.  Fitted, like Eq. (2) in 1_groups.py, to the 12 heights of Table I and the 2 passages (groups.json); three numbers."""
import sys; sys.path.insert(0, '.')      # run from the supplement folder: python exploration/12_simple_law.py
import functools, json
import numpy as np
from scipy.optimize import least_squares
import spinladder as S
S.hansen2 = functools.lru_cache(None)(S.hansen2)
def law(y, p): x0, a, c = p; u = np.abs(y) / x0; return np.sign(y) * u / (1 + u * u) ** ((1 + a) / 2) + c * y
S.friction = law
HEI = [(g + 1, (lo + hi) / 2, m, d) for g, lo, hi, n, m, d in json.load(open('exploration/groups.json'))['rows']]; PASS = ((2, .365, .010), (3, .484, .010))
def edge(k, p, upper):
    x = np.arange(.03, .74, .02); ok = np.array([np.isfinite(S.height(k, e, p)) for e in x])
    if not ok.any(): return .1
    i = np.where(ok)[0][-1 if upper else 0]; a, b = (x[i], x[i] + .02) if upper else (x[i], x[i] - .02)
    for _ in range(7): m = (a + b) / 2; a, b = (m, b) if np.isfinite(S.height(k, m, p)) else (a, m)
    return a
for rule in ('higher', 'lower'):
    ps = lambda p: [edge(k + 1, p, False) if rule == 'higher' else edge(k, p, True) for k, _, _ in PASS]
    def res(q):
        p = np.exp(q); r = []
        for k, e, m, d in HEI: h = S.height(k, e, p); r.append(((h if np.isfinite(h) else k / 2 * 1.25) - m) / np.hypot(d, .01 * m))
        return np.array(r + [(v - t) / u for v, (_, t, u) in zip(ps(p), PASS)])
    o = min((least_squares(res, np.log(s), diff_step=.03, max_nfev=40) for s in ((.43, 2., .005), (.25, 1., .01), (.2, 3., .1))), key=lambda r: r.cost); p = np.exp(o.x)
    print('%s stable spin: x0 %.3f, falls as y^-%.2f, constant lag %.4f   chi2 %.0f for 14 values, 3 numbers' % (rule, *p, 2 * o.cost)); print('  heights ', ' '.join('%.3f' % S.height(k, e, p) for k, e, _, _ in HEI)); print('  observed', ' '.join('%.3f' % m for _, _, m, _ in HEI)); print('  passages', ' '.join('%.3f' % v for v in ps(p)), ' observed 0.365 0.484', flush=True)
