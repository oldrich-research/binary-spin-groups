"""Spin-orbit ratios R = P_orb/P_rot of stars in eccentric binaries: sample, three descriptions of ln R(e), torque balance.
Needs numpy and scipy. All likelihoods are conditional on the window 0.18 < e < 0.62, 0.85 < R < 3.4."""
import os
import numpy as np
from scipy.optimize import minimize
from scipy.special import expit, logsumexp
from scipy.stats import norm, t as student

HERE = os.path.dirname(os.path.abspath(__file__))
E0, E1, Y0, Y1 = 0.18, 0.62, np.log(0.85), np.log(3.4)
CDF4 = student(4).cdf

# ---------------------------------------------------------------- samples
def table(name):
    return np.genfromtxt(os.path.join(HERE, name), delimiter='\t', names=True, dtype=None, encoding='utf-8')

def window(e, y):
    return (e > E0) & (e < E1) & (y > Y0) & (y < Y1)

def main_sample():
    """e, ln R, half ('look' or 'aside') of the stars inside the window"""
    s = table('stars.tsv'); e, y = s['e'], np.log(s['P_orb_d'] / s['P_rot_d']); w = window(e, y)
    return e[w], y[w], s['half'][w]

def mode(y, bw=0.03):
    """maximum of a Gaussian kernel density of y = ln R"""
    g = np.arange(np.log(0.65), np.log(3.6), 0.002); return g[np.argmax(np.exp(-0.5 * ((g[:, None] - y[None]) / bw) ** 2).sum(1))]

# ---------------------------------------------------------------- scatter: core + broad companion + floor
def tail(t):
    return np.exp(np.clip(t[0], -5, 0)), np.exp(np.clip(t[1], -4, 1)), t[2], expit(t[3]), expit(t[4])

def core(d, w):
    return 0.375 / w * (1 + (d / w) ** 2 / 4) ** -2.5

def wide(d, W):
    return np.exp(-0.5 * (d / W) ** 2) / (np.sqrt(2 * np.pi) * W)

def box(F, m, w):
    return F((Y1 - m) / w) - F((Y0 - m) / w)

def smooth(q, e, y):
    """quartic curve in e; 5 + 5 numbers"""
    w, W, b, f, g = tail(q[5:]); u = (e - 0.4) / 0.2; m = q[0] + u * (q[1] + u * (q[2] + u * (q[3] + u * q[4])))
    return ((1 - g) * (f * core(y - m, w) + (1 - f) * wide(y - m - b, W)) + g / (Y1 - Y0)) / ((1 - g) * (f * box(CDF4, m, w) + (1 - f) * box(norm.cdf, m + b, W)) + g)

def odds(q, e):
    s = np.exp(np.clip(q[5], -7, 1)); a = np.stack([0 * e, (e - q[3]) / s, (e - q[3]) / s + (e - q[4]) / s]); return np.exp(a - logsumexp(a, axis=0))

def ladder(q, e, y):
    """three constant heights, odds of the rungs change with e; 3 heights, 2 change-overs, 1 softness + 5"""
    w, W, b, f, g = tail(q[6:]); h = q[:3]; P = odds(q, e); m = P.T @ h
    n = f * sum(P[k] * core(y - h[k], w) for k in range(3)) + (1 - f) * wide(y - m - b, W); z = f * sum(P[k] * box(CDF4, h[k], w) for k in range(3)) + (1 - f) * box(norm.cdf, m + b, W)
    return ((1 - g) * n + g / (Y1 - Y0)) / ((1 - g) * z + g)

# ---------------------------------------------------------------- tide
J = np.arange(-12, 90)
def hansen2(e, n=4096):
    """squares of the Hansen coefficients X_j^(-3,2)(e)"""
    E = 2 * np.pi * (np.arange(n) + 0.5) / n; r = 1 - e * np.cos(E); M = E - e * np.sin(E); f = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
    return ((np.cos(2 * f[None] - J[:, None] * M[None]) * r ** -2 / n).sum(1)) ** 2

def hut(e):
    x = e * e; return (1 + 7.5 * x + 45 / 8 * x ** 2 + 5 / 16 * x ** 3) / ((1 - x) ** 1.5 * (1 + 3 * x + 3 / 8 * x ** 2))

def friction(y, p):
    """D(y) = y [1 + B/(1 + ((y + y0)/g)^2)], y = j n/Omega - 2 = j/R - 2"""
    B, y0, g = p[:3]; return y * (1 + B / (1 + ((y + y0) / g) ** 2))

EG = np.arange(0.14, 0.67, 0.01); LR = np.linspace(np.log(0.93), np.log(4.2), 1100); YJ = J[:, None] / np.exp(LR)[None] - 2
Z, ZW = np.polynomial.hermite_e.hermegauss(15); ZW = ZW / ZW.sum(); _W = {}
def spins(p, below=True):
    """ln R of the stable zero of the torque on the grid (e, strength of the peak); lowest ('below') or highest zero"""
    if 'w' not in _W: _W['w'] = np.array([hansen2(x) for x in EG])
    B, y0, g, sB = p; T0 = _W['w'] @ YJ; T1 = _W['w'] @ (YJ / (1 + ((YJ + y0) / g) ** 2)); out = np.empty((len(EG), len(Z))); n = np.arange(len(EG))
    for i, z in enumerate(Z):
        t = T0 + B * np.exp(sB * z) * T1; c = (t[:, :-1] > 0) & (t[:, 1:] <= 0); k = c.argmax(1) if below else c.shape[1] - 1 - c[:, ::-1].argmax(1); a, b = t[n, k], t[n, k + 1]
        r = LR[k] + (LR[k + 1] - LR[k]) * a / (a - b); r[~c.any(1)] = LR[-1]; out[:, i] = r
    return out

def peak(q, e, y, below=True, se=0.022):
    """friction peak: B, y0, g, spread of ln B + 5; the error se of e enters by a three-point rule"""
    p = np.exp(q[:4]); p[3] = min(p[3], 2.5); w, W, b, f, g = tail(q[4:]); L = spins(p, below); n = z = 0
    for s, ws in ((-1.732, 1 / 6), (0, 2 / 3), (1.732, 1 / 6)):
        x = np.clip(e + s * se, EG[0], EG[-1] - 1e-6); i = np.clip(np.searchsorted(EG, x) - 1, 0, len(EG) - 2); l = np.where(((x - EG[i]) / 0.01 < 0.5)[:, None], L[i], L[i + 1]); m = l @ ZW
        n = n + ws * (f * core(y[:, None] - l, w) @ ZW + (1 - f) * wide(y - m - b, W)); z = z + ws * (f * box(CDF4, l, w) @ ZW + (1 - f) * box(norm.cdf, m + b, W))
    return ((1 - g) * n + g / (Y1 - Y0)) / ((1 - g) * z + g)

DENS = {'smooth': smooth, 'ladder': ladder, 'peak': peak}
def lnl(kind, q, e, y):
    return np.log(DENS[kind](np.asarray(q, float), e, y) + 1e-300)

START = {'smooth': [.45, .45, .1, 0, 0, -2.9, -1.3, -.1, -.3, -2.2], 'ladder': [.085, .495, .815, .365, .485, -3.3, -3.2, -1.3, -.1, -.2, -1.4], 'peak': [3.4, -1.3, -2.3, .1, -3.2, -1.3, -.1, .3, -1.2]}
STEP = {'smooth': [.03] * 5 + [.2] * 5, 'ladder': [.03] * 5 + [.3] + [.2] * 5, 'peak': [.25, .08, .2, .2, .15, .15, .1, .3, .3]}
def fit(kind, e, y, start=None, tries=2, seed=2, steps=6000):
    rng = np.random.default_rng(seed); q0 = np.array(START[kind] if start is None else start, float); st = np.array(STEP[kind]); best = None
    for k in range(tries):
        q = q0 + (k > 0) * st * rng.normal(size=len(q0))
        for _ in range(2):
            o = minimize(lambda v: -lnl(kind, v, e, y).sum(), q, method='Nelder-Mead', options=dict(maxiter=steps, maxfev=steps, xatol=1e-4, fatol=2e-3, initial_simplex=np.vstack([q, q + np.diag(st)]))); q = o.x
        if best is None or o.fun < best.fun: best = o
    return best.x, -best.fun

# ---------------------------------------------------------------- median star
def height(k, e, p):
    """stable zero of the torque just above R = k/2, nan if the star is spun through"""
    g = k / 2 * (1 + np.linspace(-0.02, 0.22, 400)); g = g[g < (k + 1) / 2 - 0.01]; t = (hansen2(e)[:, None] * friction(J[:, None] / g[None] - 2, p)).sum(0); s = np.where((t[:-1] > 0) & (t[1:] <= 0))[0]
    return g[s[0]] + (g[s[0] + 1] - g[s[0]]) * t[s[0]] / (t[s[0]] - t[s[0] + 1]) if len(s) else np.nan

def span(k, p, grid=np.arange(0.02, 0.75, 0.005)):
    ok = [x for x in grid if np.isfinite(height(k, x, p))]; return (min(ok), max(ok)) if ok else (np.nan, np.nan)

def needed(e, R, k):
    """friction that the slow component k must have to balance all others, if D = y for them"""
    w = hansen2(e); y = J / R - 2; o = J != k; return y[~o][0], -(w[o] * y[o]).sum() / w[~o][0]
