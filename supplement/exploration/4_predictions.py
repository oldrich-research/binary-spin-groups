"""What Eq. (2) implies with its maximum at 1/3 of the spin and stars on the highest stable spin (fits.json, 'third both'): ranges and heights of the groups for the median star, passages and their shift with the strength B, strength in subsamples (only B, core share and floor free)."""
import sys; sys.path.insert(0, '.')      # run from the supplement folder: python exploration/4_predictions.py
import json
import numpy as np
from scipy.optimize import minimize
import spinladder as S

q = np.array(json.load(open('exploration/fits.json'))['third both']['q']); B, y0, g, sB = np.exp(q[:4]); p = (B, y0, g); print('B %.1f  y0 %.3f  g %.3f  spread of ln B %.2f' % (B, y0, g, sB))
def edge(k, p, upper):
    x = np.arange(.02, .76, .01); ok = np.array([np.isfinite(S.height(k, e, p)) for e in x])
    if not ok.any(): return np.nan
    i = np.where(ok)[0][-1 if upper else 0]; a, b = (x[i], x[i] + .01) if upper else (x[i], x[i] - .01)
    for _ in range(7): m = (a + b) / 2; a, b = (m, b) if np.isfinite(S.height(k, m, p)) else (a, m)
    return a
R = {k: (edge(k, p, False), edge(k, p, True)) for k in (2, 3, 4, 5, 6)}
for k in (2, 3, 4, 5): a, b = max(R[k][0], .02), R[k + 1][0]; print('group %d (component %d)  exists e %.3f-%.3f, highest spin for e %.3f-%.3f  R there %.2f-%.2f, middle %.2f  (R at the maximum of the friction %.2f)' % (k - 1, k, a, R[k][1], a, b, S.height(k, a + .003, p), S.height(k, b, p), S.height(k, (a + b) / 2, p), k / (2 - y0)))
print('overlap of neighbours: ', '  '.join('%d/%d e %.3f-%.3f' % (k - 1, k, R[k + 1][0], R[k][1]) for k in (2, 3, 4)))
u = np.array([[edge(k, (B * f, y0, g), False) for k in (3, 4, 5)] for f in (np.exp(-1), np.exp(1))]); s = (u[1] - u[0]) / 2; print('de/dlnB of the passages', s.round(3), ' logistic width expected (spread of ln B and error 0.022 of e):', (np.hypot(s * sB, .022) / 1.814).round(3))
t = S.table('stars.tsv'); e, y = t['e'], np.log(t['P_orb_d'] / t['P_rot_d']); w = S.window(e, y); T, P = t['Teff'], t['P_orb_d']; L = lambda v, k: np.log(S.peak(np.r_[v[0], q[1:4], q[4:7], v[1], v[2]], e[k], y[k], below=False) + 1e-300).sum()
def strength(name, k):
    k = k & w; f = lambda v: -L(v, k); v0 = [q[0], q[7], q[8]]; o = minimize(f, v0, method='Nelder-Mead', options=dict(maxiter=220, xatol=.02, fatol=.02, initial_simplex=[v0, [q[0] + .7, v0[1], v0[2]], [v0[0], v0[1] + .5, v0[2]], [v0[0], v0[1], v0[2] + .5]])); v = o.x; c = f([v[0] - .5, v[1], v[2]]) + f([v[0] + .5, v[1], v[2]]) - 2 * o.fun
    print('%-16s n %4d  change of ln B %+.2f +- %.2f  share in the core %.2f  floor %.2f' % (name, k.sum(), v[0] - q[0], .5 / np.sqrt(max(c, 1e-3)), S.expit(v[1]) * (1 - S.expit(v[2])), S.expit(v[2])), flush=True)
for a, b in ((5000, 5200), (5200, 5500), (5500, 5900), (5900, 6900)): strength('%d-%d K' % (a, b), (T >= a) & (T < b))
for a, b in ((6, 9), (9, 13), (13, 20)): strength('P_orb %d-%d d' % (a, b), (P >= a) & (P < b))
