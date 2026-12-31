"""Two descriptions of ln R(e), R = P_orb/P_rot, with the same scatter model.
Scatter: core (Student t, 4 degrees of freedom, width w), a broad companion (normal, width W, shifted by b) and a flat floor on the window.
 smooth: the core follows a quartic in e.            ladder: the core stands on three constant heights; the rung is drawn with odds that change with e.
Window: 0.18 < e < 0.62, 0.85 < R < 3.4."""
import numpy as np
from scipy.optimize import minimize
from scipy.special import logsumexp, expit
Y0, Y1 = np.log(.85), np.log(3.4); E0, E1 = .18, .62
def _core(z, w): return (1+z*z/4)**-2.5*.375/w
def _wide(d, W): return np.exp(-.5*(d/W)**2)/(2.5066*W)
def _tail(t): return np.exp(np.clip(t[0], -5, 0)), np.exp(np.clip(t[1], -4, 1)), t[2], expit(t[3]), expit(t[4])
def curve(p, e): u = (e-.4)/.2; return p[0]+p[1]*u+p[2]*u**2+p[3]*u**3+p[4]*u**4
def dens_smooth(q, e, y):
    w, W, b, f, g = _tail(q[5:]); m = curve(q[:5], e); return (1-g)*(f*_core((y-m)/w, w)+(1-f)*_wide(y-m-b, W))+g/(Y1-Y0)
def odds(q, e):
    s = np.exp(np.clip(q[5], -7, 1)); a = np.stack([np.zeros_like(e), (e-q[3])/s, (e-q[3])/s+(e-q[4])/s]); return np.exp(a-logsumexp(a, axis=0))
def dens_ladder(q, e, y):
    w, W, b, f, g = _tail(q[6:]); h = q[:3]; P = odds(q, e); core = sum(P[k]*_core((y-h[k])/w, w) for k in range(3)); m = (P*h[:, None]).sum(0); return (1-g)*(f*core+(1-f)*_wide(y-m-b, W))+g/(Y1-Y0)
START = {'smooth': np.array([.45, .45, .1, 0, 0, -2.9, -1.3, -.1, -.3, -2.2]), 'ladder': np.array([.085, .495, .815, .365, .492, -3.2, -2.9, -1.3, -.1, -.3, -2.2])}
STEP = {'smooth': np.array([.02]*5+[.2]*5), 'ladder': np.array([.02]*5+[.3]+[.2]*5)}
DENS = {'smooth': dens_smooth, 'ladder': dens_ladder}
def fit(kind, e, y, n=8, seed=4, start=None):
    rng = np.random.default_rng(seed); D = DENS[kind]; f = lambda q: -np.log(D(q, e, y)+1e-300).sum(); best = None
    for _ in range(n):
        q = (START[kind] if start is None else start)+STEP[kind]*rng.normal(size=len(START[kind]))
        for _ in range(3): o = minimize(f, q, method='Nelder-Mead', options=dict(maxiter=12000, maxfev=12000, xatol=1e-4, fatol=1e-3)); q = o.x
        if best is None or o.fun < best.fun: best = o
    return best.x, -best.fun
def window(e, y): return (e > E0)&(e < E1)&(y > Y0)&(y < Y1)
def draw(kind, q, e, rng):
    """one y per e from the model, inside the window"""
    y = np.full(len(e), np.nan); todo = np.ones(len(e), bool); t = q[5:] if kind == 'smooth' else q[6:]; w, W, b, f, g = _tail(t)
    while todo.any():
        ee = e[todo]; n = len(ee); u = rng.random(n); c = rng.random(n) < f
        if kind == 'smooth': m = mc = curve(q[:5], ee)
        else: P = odds(q, ee); k = (rng.random(n)[None] > np.cumsum(P, 0)).sum(0).clip(0, 2); mc = q[:3][k]; m = (P*q[:3, None]).sum(0)
        v = np.where(u < g, rng.uniform(Y0, Y1, n), np.where(c, mc+w*rng.standard_t(4, n), m+b+W*rng.normal(size=n))); ok = (v > Y0)&(v < Y1); i = np.where(todo)[0]; y[i[ok]] = v[ok]; todo[i[ok]] = False
    return y
