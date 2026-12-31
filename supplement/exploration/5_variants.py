"""Where does the friction maximum sit?  Variants of Eq. (2) with the same scatter model, fitted to stars grouped in four ranges of P_orb.
 spin: y0, g constant | time: y0, g proportional to P_orb/R (fixed tidal frequency) | odd: maximum on both sides of rest | rest: maximum at rest, y0 = 0 | rest-time: the same at fixed frequency | rest-shift: maximum at rest, and the spots turn faster than the layer that feels the tide by a common factor (in the place of y0).
usage: 5_variants.py VARIANT [highest]   (about ten minutes each; 'highest': stars on the highest instead of the lowest stable spin)"""
import sys; sys.path.insert(0, '.')      # run from the supplement folder: python exploration/5_variants.py
import json, sys
import numpy as np
from scipy.optimize import minimize
from scipy.stats import norm
import spinladder as S

t = S.table('stars.tsv'); e, y = t['e'], np.log(t['P_orb_d'] / t['P_rot_d']); w = S.window(e, y); e, y, P, h = e[w], y[w], t['P_orb_d'][w], t['half'][w]; W2 = np.array([S.hansen2(x) for x in S.EG]); RG = np.exp(S.LR)
BIN = [(P >= a) & (P < b) for a, b in ((6, 8.5), (8.5, 11), (11, 14), (14, 20))]; PM = [np.median(P[b]) for b in BIN]; HIGH = len(sys.argv) > 2
def spins(p, Po, kind):
    B, y0, g, sB = p; s = Po / RG[None] / 10 if kind in ('time', 'rest-time') else 1.; Y = S.YJ
    if kind.startswith('rest'): pk = 1 / (1 + (Y / (g * s)) ** 2)
    else: pk = 1 / (1 + ((Y + y0 * s) / (g * s)) ** 2) + (1 / (1 + ((Y - y0) / g) ** 2) if kind == 'odd' else 0)
    T0, T1 = W2 @ Y, W2 @ (Y * pk); out = np.empty((len(S.EG), len(S.Z))); n = np.arange(len(S.EG))
    for i, z in enumerate(S.Z): q = T0 + B * np.exp(sB * z) * T1; c = (q[:, :-1] > 0) & (q[:, 1:] <= 0); k = c.shape[1] - 1 - c[:, ::-1].argmax(1) if HIGH else c.argmax(1); a, b = q[n, k], q[n, k + 1]; r = S.LR[k] + (S.LR[k + 1] - S.LR[k]) * a / (a - b); r[~c.any(1)] = S.LR[-1]; out[:, i] = r
    return out + (np.log(y0) if kind == 'rest-shift' else 0)
def lnL(q, kind, sel):
    p = np.exp(q[:4]); p[3] = min(p[3], 2.5); tot = 0; keep = S.spins
    for b, Po in zip(BIN, PM):
        k = b & sel; S.spins = lambda *a, **c: spins(p, Po, kind); tot += S.lnl('peak', q, e[k], y[k]).sum(); S.spins = keep
    return tot
def fit(kind, sel):
    q = np.array(json.load(open('frozen.json'))['peak']); st = {'spin': [q], 'time': [q + np.r_[0, np.log(1.5), np.log(1.5), np.zeros(6)], q], 'odd': [np.r_[np.log([32, .239, .04, 1.2]), q[4:]]], 'rest-shift': [np.r_[np.log([30, 1.09, .08, 1.]), q[4:]], np.r_[np.log([150, 1.08, .03, 1.2]), q[4:]]]}.get(kind, [np.r_[np.log([30, .27, .08, 1.]), q[4:]], np.r_[np.log([100, .27, .03, 1.]), q[4:]]]); D = np.diag([.3, .1, .2, .2, .15, .15, .1, .3, .3])
    D = np.diag([.3, .03, .2, .2, .15, .15, .1, .3, .3]) if kind == 'rest-shift' else D
    if HIGH: h = np.array(json.load(open('exploration/frozen_third.json'))['third']); st = {'spin': [h], 'time': [h + np.r_[0, np.log(1.4), np.log(1.4), np.zeros(6)], h + np.r_[0, np.log(1.1), np.log(1.1), np.zeros(6)]], 'odd': [h]}.get(kind, st)
    o = min((minimize(lambda v: -lnL(v, kind, sel), s, method='Nelder-Mead', options=dict(maxiter=1400, maxfev=1400, xatol=1e-3, fatol=1e-2, initial_simplex=np.vstack([s, s + D]))) for s in st), key=lambda r: r.fun); return o.x, -o.fun
if __name__ == '__main__':
    k = sys.argv[1]; l = h == 'look'; (a, La), (b, Lb), (c, Lc) = fit(k, l), fit(k, ~l), fit(k, l | True); print(('highest ' if HIGH else '') + '%-9s lnL look %.1f aside %.1f both %.1f | look fit scored on aside %.1f, aside fit on look %.1f | both: B %.1f y0 %.3f g %.3f spread %.2f' % (k, La, Lb, Lc, lnL(a, k, ~l), lnL(b, k, l), *np.exp(c[:4])))
