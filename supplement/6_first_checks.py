"""Table II: the eleven checks fixed before the second half was opened, as in the sealed program. usage: 6_first_checks.py [look|aside]"""
import sys
import numpy as np
from scipy.optimize import minimize
import spinladder as S
def mode4(y, bw=.03, g=np.arange(np.log(.65), np.log(3.6), .004)): return g[np.argmax(np.exp(-.5 * ((g[:, None] - y[None]) / bw) ** 2).sum(1))]      # grid of the sealed program: 0.004 in ln R

s = S.table('stars_full_precision.tsv'); half = sys.argv[1] if len(sys.argv) > 1 else 'aside'; EB = np.array([.18, .24, .30, .36, .42, .48, .54, .60]); NB = 7; LO, HI = np.log(.7), np.log(3.5); C0 = np.array([.25, .41, .53]); G = lambda x, m, v: np.exp(-.5 * ((x - m) / v) ** 2) / v / 2.50663
def data(h): k = (s['half'] == h) & (s['e'] >= .18) & (s['e'] < .60); x = np.log(s['P_orb_d'] / s['P_rot_d']); k &= (x > LO) & (x < HI); return x[k], s['e'][k]
def fit_steps(x, e, it=250):                                            # three tilted steps, one symmetric width, flat background; shares free in seven ranges of e (EM)
    ib = np.digitize(e, EB) - 1; a = np.log([1.09, 1.62, 2.28]); b = np.zeros(3); A = np.full((NB, 4), .25); v = .06
    for _ in range(it):
        m = a + b * (e[:, None] - C0); g = np.c_[np.full(len(x), 1 / (HI - LO)), G(x[:, None], m, v)] * A[ib]; w = g / g.sum(1)[:, None]
        for q in range(NB): t = w[ib == q].sum(0) + .3; A[q] = t / t.sum()
        for j in range(3):
            W = w[:, j + 1]; u = e - C0[j]; s0, s1, s2, t0, t1 = W.sum(), (W * u).sum(), (W * u * u).sum(), (W * x).sum(), (W * u * x).sum(); b[j] = np.clip((s0 * t1 - s1 * t0) / (s0 * (s2 + 2e-3) - s1 ** 2), -.5, 1.5); a[j] = (t0 - b[j] * s1) / s0
        v = np.clip(np.sqrt((w[:, 1:] * (x[:, None] - m) ** 2).sum() / w[:, 1:].sum()), .02, .2)
    return a.copy(), b.copy(), A, v
def d_steps(f, x, e, z=False):
    a, b, A, v = f; m = a + b * (e[:, None] - C0); A = A[np.digitize(e, EB) - 1]; d = (np.c_[np.full(len(x), 1 / (HI - LO)), G(x[:, None], m, v)] * A).sum(1); c = S.norm.cdf; return d / (A[:, 0] + (A[:, 1:] * (c((HI - m) / v) - c((LO - m) / v))).sum(1)) if z else d
def fit_curve(x, e, it=250):                                            # quadratic in ln(constant-lag ratio), two widths, flat background (EM)
    ib = np.digitize(e, EB) - 1; h = np.log(S.hut(e)); B = np.array([h ** i for i in range(3)]).T; best = None
    for c0, k0 in ((-.15, .9), (0., .6), (-.1, .75), (0., 1.)):
        th = np.r_[c0, k0, 0.]; A = np.full((NB, 3), 1 / 3); v1, v2 = .06, .2
        for _ in range(it):
            m = B @ th; g = np.c_[np.full(len(x), 1 / (HI - LO)), G(x, m, v1), G(x, m, v2)] * A[ib]; t = g.sum(1); w = g / t[:, None]
            for q in range(NB): u = w[ib == q].sum(0) + .3; A[q] = u / u.sum()
            W = w[:, 1] / v1 ** 2 + w[:, 2] / v2 ** 2; th = np.linalg.solve((B * W[:, None]).T @ B + 1e-6 * np.eye(3), (B * W[:, None]).T @ x); r = (x - B @ th) ** 2; v1 = np.clip(np.sqrt((w[:, 1] * r).sum() / w[:, 1].sum()), .02, .12); v2 = np.clip(np.sqrt((w[:, 2] * r).sum() / w[:, 2].sum()), .08, .5)
        if best is None or np.log(t).sum() > best[0]: best = (np.log(t).sum(), th, A, v1, v2)
    return best[1:]
def d_curve(f, x, e, z=False):
    th, A, v1, v2 = f; h = np.log(S.hut(e)); m = th[0] + th[1] * h + th[2] * h ** 2; A = A[np.digitize(e, EB) - 1]; d = A[:, 0] / (HI - LO) + A[:, 1] * G(x, m, v1) + A[:, 2] * G(x, m, v2); c = S.norm.cdf; return d / (A[:, 0] + sum(A[:, i] * (c((HI - m) / v) - c((LO - m) / v)) for i, v in ((1, v1), (2, v2)))) if z else d
def passages(x, e, f):
    a, b, _, v = f; g = G(x[:, None], a + b * (e[:, None] - C0), v); out = []
    for j, (lo, hi) in enumerate(((.22, .44), (.36, .58))):
        k = (e > lo) & (e < hi) & (g[:, j] + g[:, j + 1] > .3); p1, p2, u = g[k, j], g[k, j + 1], e[k]
        def nl(t): q = 1 / (1 + np.exp(-(u - t[0]) / np.exp(t[1]))); return -np.log(p1 * (1 - q) + p2 * q + 1e-9).sum() + .5 * (t[1] - np.log(.04)) ** 2
        out.append(min((minimize(nl, [c, np.log(.03)], method='Nelder-Mead') for c in (.3, .4, .5)), key=lambda r: r.fun).x[0])
    return np.array(out)
def ratio(e, k): w = S.hansen2(e); return (w[S.J > k].sum() - w[S.J < k].sum()) / w[S.J == k][0]
x, e = data(half); xl, el = data('look'); md = lambda lo, hi: np.exp(mode4(x[(e >= lo) & (e < hi)])); print(half, len(x), 'stars'); L = []
def check(name, v, lo, hi): L.append(lo <= v <= hi); print('%-46s %8.3f   allowed %.3f to %.3f   %s' % (name, v, lo, hi, 'passed' if L[-1] else 'MISSED'))
for n, a, b, lo, hi in (('height 1, e .20-.32', .20, .32, 1.05, 1.13), ('height 2, e .37-.46', .37, .46, 1.55, 1.70), ('height 3, e .49-.57', .49, .57, 2.18, 2.36)): check(n, md(a, b), lo, hi)
for n, a, b, hi in (('growth 1', (.19, .23), (.29, .33), 1.12), ('growth 2', (.35, .39), (.42, .47), 1.12), ('growth 3', (.47, .51), (.53, .58), 1.10)): check(n, md(*b) / md(*a), .9, hi)
f = fit_steps(x, e); J = passages(x, e, f); rng = np.random.default_rng(0); bj = np.array([passages(x[i], e[i], fit_steps(x[i], e[i], 80)) for i in (rng.integers(0, len(x), len(x)) for _ in range(40))]); check('first passage', J[0], .335, .385); check('second passage', J[1], .455, .510)
fs, fc = fit_steps(xl, el), fit_curve(xl, el); D = np.log(d_steps(fs, x, e) / d_curve(fc, x, e)); check('lnL steps - smooth, fitted on the look half', D.sum(), 10, 1e9); print('%46s %8.3f   (+- %.1f)' % ('the same, normalised on 0.7 < R < 3.5', np.log(d_steps(fs, x, e, True) / d_curve(fc, x, e, True)).sum(), D.std() * np.sqrt(len(x))))
r = [ratio(J[0], 2), ratio(J[1], 3)]; rb = np.array([[ratio(np.clip(a, .15, .7), 2), ratio(np.clip(b, .15, .7), 3)] for a, b in bj]).std(0); check('friction ratio at the passages, difference/sigma', abs(r[0] - r[1]) / np.hypot(*rb), 0, 2.5)
R = s['P_orb_d'] / s['P_rot_d']; k = (s['half'] == half) & (s['e'] >= .58) & (s['e'] < .70); c = lambda a, b: ((R[k] >= a) & (R[k] < b)).sum() / np.log(b / a); check('density at R 2.65-3.05 / beside, e .58-.70', c(2.65, 3.05) / ((c(2.30, 2.65) + c(3.05, 3.51)) / 2), 1.0001, 99); print('passed %d of %d' % (sum(L), len(L)))
