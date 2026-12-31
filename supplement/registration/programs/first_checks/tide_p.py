"""Equilibrium spin R(e;p) of a star in an eccentric orbit when the tidal friction per component goes as sign(w)|w|^p, w = k n - 2 Omega:
 sum_k X_k(e)^2 sign(k-2R)|k-2R|^p = 0  (torque of the l=m=2 tide).  p=1: Hut (constant time lag). p->0: constant Q, steps 1, 3/2, ...
Hansen coefficients X_k^{-3,2}(e) by quadrature over the eccentric anomaly. Table saved for interpolation."""
import numpy as np, os
from scipy.optimize import brentq
F = 'PRIVATE/scratch/dr4-first-look/tide_p.npz'
def hansen(e, K):
    n = 4096; E = 2*np.pi*(np.arange(n)+.5)/n; r = 1-e*np.cos(E); M = E-e*np.sin(E); f = 2*np.arctan2(np.sqrt(1+e)*np.sin(E/2), np.sqrt(1-e)*np.cos(E/2)); w = r**-3*r/n           # (a/r)^3 dM = (a/r)^3 (r/a) dE
    return np.array([(w*np.cos(2*f-k*M)).sum() for k in K])
def torque(R, X2, K, p): w = K-2*R; return (X2*np.sign(w)*np.abs(w)**p).sum()
def table(es, ps):
    T = np.zeros((len(ps), len(es)))
    for j, e in enumerate(es):
        K = np.arange(-6, 60 if e > .3 else 40); X2 = hansen(e, K)**2
        for i, p in enumerate(ps):
            g = np.linspace(.9, 6, 2041)+1e-4; t = np.array([torque(R, X2, K, p) for R in g]); s = np.where((t[:-1] > 0)&(t[1:] <= 0))[0]   # stable zeros; start from below (spin-up) takes the first
            T[i, j] = brentq(torque, g[s[0]], g[s[0]+1], args=(X2, K, p)) if len(s) else np.nan
    return T
if __name__ == '__main__' or not os.path.exists(F):
    es = np.r_[0, np.arange(.01, .62, .01)]; ps = np.r_[.05, np.arange(.1, 1.55, .1)]; T = table(es, ps); np.savez(F, es=es, ps=ps, T=T)
    from spin_look import hut
    print('check p=1 against Hut:', np.abs(T[list(np.round(ps, 2)).index(1.0)]-hut(es)).max())
    for i, p in enumerate(ps): print('p=%.2f'%p, ' '.join('%.3f'%T[i, list(np.round(es, 2)).index(x)] for x in (.05, .1, .15, .2, .25, .3, .35, .4, .5)))
z = np.load(F) if os.path.exists(F) else None
def lnR(e, p):
    es, ps, T = z['es'], z['ps'], np.log(z['T']); i = np.clip(np.searchsorted(ps, p)-1, 0, len(ps)-2); u = (p-ps[i])/(ps[i+1]-ps[i]); return (1-u)*np.interp(e, es, T[i])+u*np.interp(e, es, T[i+1])
