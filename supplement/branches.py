"""Three overlapping branches of ln R that rise linearly with e, with shares that change smoothly with e (14 numbers), the same with constant shares (13 numbers), and the smooth curve of spinladder.py (10 numbers).  All densities are normalised on the window 0.18 < e < 0.62, 0.85 < R < 3.4.
Parameters: heights ln R at e = 0.27, 0.42, 0.54; [two changes of e with equal odds, ln of the logistic width | two log odds]; three slopes d ln R/de; scatter (core width, broad width, offset of the broad part, its share, share of the floor)."""
import numpy as np
from scipy.optimize import minimize
import spinladder as S
C = np.array([.27, .42, .54])
def split(kind, q): return (q[:3], q[3:6], q[6:9], q[9:]) if kind == 'branches' else (q[:3], q[3:5], q[5:8], q[8:])
def shares(kind, q, e):                                                 # shares of the three branches among the stars of the narrow part
    c = split(kind, np.asarray(q, float))[1]; e = np.asarray(e, float)
    if kind == 'constant': a = np.stack([0 * e, 0 * e + c[0], 0 * e + c[0] + c[1]])
    else: s = np.exp(np.clip(c[2], -7, 1)); a = np.stack([0 * e, (e - c[0]) / s, (e - c[0]) / s + (e - c[1]) / s])
    return np.exp(a - S.logsumexp(a, axis=0))
def parts(kind, q, e, y):                                               # densities inside the window: three branches, broad part, floor; and their fractions before the cut
    h, _, sl, t = split(kind, np.asarray(q, float)); w, W, b, f, g = S.tail(t); H = h[:, None] + sl[:, None] * (e[None] - C[:, None]); P = shares(kind, q, e); m = (P * H).sum(0)
    D = [S.core(y - H[k], w) for k in range(3)] + [S.wide(y - m - b, W), np.full(len(e), 1 / (S.Y1 - S.Y0))]; B = [S.box(S.CDF4, H[k], w) for k in range(3)] + [S.box(S.norm.cdf, m + b, W), np.ones(len(e))]; F = [(1 - g) * f * P[k] for k in range(3)] + [np.full(len(e), (1 - g) * (1 - f)), np.full(len(e), g)]
    return np.array(D), np.array(B), np.array(F)
def dens(kind, q, e, y):
    if kind == 'smooth': return S.smooth(np.asarray(q, float), e, y)
    D, B, F = parts(kind, q, e, y); return (F * D).sum(0) / (F * B).sum(0)
def lnl(kind, q, e, y, extra=None):                                     # extra: additional error of e, averaged with three points
    if extra is None: return np.log(dens(kind, q, e, y) + 1e-300)
    return np.log(sum(v * dens(kind, q, np.clip(e + s * extra, .1, .68), y) for s, v in ((-1.732, 1 / 6), (0, 2 / 3), (1.732, 1 / 6))) + 1e-300)
START = {'branches': [.09, .495, .85, .365, .485, -3.4, .47, .55, 1.1, -3., -1.5, -.05, .1, -1.4], 'constant': [.09, .495, .85, 0., -.7, .47, .55, 1.1, -3., -1.5, -.05, .1, -1.4]}
STEP = {'branches': [.03] * 5 + [.3] + [.2] * 8, 'constant': [.03] * 3 + [.4, .4] + [.2] * 8}
def fit(kind, e, y, starts=(), seed=3, tries=4):
    rng = np.random.default_rng(seed); st = np.array(STEP[kind]); best = None
    for k in range(tries + len(starts)):
        q = np.array(starts[k] if k < len(starts) else START[kind], float) + (k > len(starts)) * st * rng.normal(size=len(st))
        for _ in range(3): o = minimize(lambda v: -lnl(kind, v, e, y).sum(), q, method='Nelder-Mead', options=dict(maxiter=6000, maxfev=6000, xatol=1e-4, fatol=2e-3, adaptive=True, initial_simplex=np.vstack([q, q + np.diag(st)]))); q = o.x
        if best is None or o.fun < best.fun: best = o
    return best.x, -best.fun
def binned(q, e, y, bins, extra=None, n=200, seed=1):
    """share of each branch in ranges of e, with positions, slopes and widths kept and all five fractions free in every range; errors from resampling"""
    rng = np.random.default_rng(seed); D, B, F = parts('branches', q, np.asarray(e), np.asarray(y)); out = []
    def em(d, b, p):
        for _ in range(300): r = p[:, None] * d; r /= r.sum(0); v = (p[:, None] * b); u = v / v.sum(0); N = (p[:, None] * b).sum(0); w = r.sum(1) + (p[:, None] * (1 - b) / N).sum(1); p2 = w / w.sum(); p = p2
        return p
    for lo, hi in bins:
        k = np.where((e >= lo) & (e < hi))[0]
        if len(k) < 5: out.append((lo, hi, len(k), [np.nan] * 3, [np.nan] * 3, np.nan, np.nan)); continue
        g = lambda i: em(D[:, i], B[:, i], F[:, i].mean(1) * .5 + .1); p = g(k); R = np.array([g(rng.choice(k, len(k))) for _ in range(n)]); s = lambda p: p[:3] / p[:3].sum(); Rs = np.array([s(v) for v in R]); out.append((lo, hi, len(k), s(p), Rs.std(0), p[:3].sum(), R[:, :3].sum(1).std()))
    return out
