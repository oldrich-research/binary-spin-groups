"""The friction peak against single stars. Every star has its own peak strength B (log-normal spread sB); its spin is the lowest stable zero of the torque ('below': spun up from slow rotation) or the highest ('above': spun down from fast rotation).
D(y) = f(y)[1+B/(1+((y+y0)/g)^2)]. Same scatter model as in models.py. Numbers: B, y0, g, sB + 5 of the scatter = 9 (ladder 11, smooth curve 10)."""
import numpy as np, sys, json
sys.path.insert(0, 'PRIVATE/units/first-look/GAIA_DR4/code')
import models as M
from tide_p import hansen
from scipy.optimize import minimize
J = np.arange(-12, 90); EG = np.arange(.14, .67, .01); WE = np.array([hansen(x, J)**2 for x in EG]); RG = np.exp(np.linspace(np.log(.93), np.log(4.2), 1100)); Y = J[:, None]/RG[None]-2
Z, ZW = np.polynomial.hermite_e.hermegauss(15); ZW = ZW/ZW.sum(); BG = {'lag': lambda y: y, 'mix': lambda y: y/(1+np.abs(y)), 'fast': lambda y: y/(1+y*y)}
def roots(p, bg='lag', rule='below', odd=False):
    """ln R on the grid (e, B node)"""
    B, y0, g, sB = p; f = BG[bg](Y); T0 = WE@f; pk = 1/(1+((Y+y0)/g)**2)+(1/(1+((Y-y0)/g)**2) if odd else 0); T1 = WE@(f*pk); out = np.empty((len(EG), len(Z)))
    for i, z in enumerate(Z):
        t = T0+B*np.exp(sB*z)*T1; c = (t[:, :-1] > 0)&(t[:, 1:] <= 0); k = c.argmax(1) if rule == 'below' else c.shape[1]-1-c[:, ::-1].argmax(1); a = t[np.arange(len(EG)), k]; b = t[np.arange(len(EG)), k+1]; r = np.log(RG[k])+(np.log(RG[k+1])-np.log(RG[k]))*a/(a-b); r[~c.any(1)] = np.log(4.2); out[:, i] = r
    return out
def dens(q, e, y, bg, rule, odd=False, se=.022):
    p = np.exp(q[:4]); p[3] = min(p[3], 2.5); w, W, b, f, g = M._tail(q[4:]); L = roots(p, bg, rule, odd); d = 0
    for s, ws in ((-1.225, .1667), (0, .6667), (1.225, .1667)):                                                    # error of e, three-point rule
        x = np.clip(e+s*np.sqrt(2)*se/np.sqrt(2)*1.414, EG[0], EG[-1]-1e-6) if s else e; i = np.clip(np.searchsorted(EG, x)-1, 0, len(EG)-2); u = ((x-EG[i])/.01)[:, None]; near = u < .5; l = np.where(near, L[i], L[i+1]); m = (ZW*l).sum(1); d = d+ws*(f*(ZW*M._core((y[:, None]-l)/w, w)).sum(1)+(1-f)*M._wide(y-m-b, W))
    return (1-g)*d+g/(M.Y1-M.Y0)
def fit(e, y, bg, rule, odd=False, n=3, seed=1, starts=((20, .27, .08, .6), (10, .25, .06, .5), (30, .30, .10, .8))):
    rng = np.random.default_rng(seed); f = lambda q: -np.log(dens(q, e, y, bg, rule, odd)+1e-300).sum(); best = None
    for s in starts[:n]:
        q = np.r_[np.log(s), -2.9, -1.3, -.1, -.3, -2.2]+np.r_[np.zeros(4), .1*rng.normal(size=5)]
        for _ in range(2): o = minimize(f, q, method='Nelder-Mead', options=dict(maxiter=2500, maxfev=2500, xatol=1e-3, fatol=1e-2, initial_simplex=np.vstack([q, q+np.diag([.3, .1, .3, .3, .2, .2, .1, .3, .3])]))); q = o.x
        if best is None or o.fun < best.fun: best = o
    return best.x, -best.fun
def main(F):
    R = np.genfromtxt(F, delimiter='\t', names=True, dtype=None, encoding='utf-8', skip_header=1); k = (R['P_orb_d'] >= 6)&(R['P_orb_d'] < 20)&(R['e_err'] < .05)&(R['Teff'] >= 5000)&(R['Teff'] < 6900); R = R[k]; e, y = R['e'].astype(float), np.log(R['R'].astype(float)); w = M.window(e, y); return e[w], y[w], R['half'][w]
if __name__ == '__main__':
    e, y, h = main('../../first-look/GAIA_DR4/data/spin_orbit_tess.tsv'); P = json.load(open('../data/frozen_params.json')); l = h == 'look'; bg, rule = sys.argv[1], sys.argv[2]; odd = len(sys.argv) > 3
    q, L = fit(e[l], y[l], bg, rule, odd); s = ~l; lad = np.log(M.dens_ladder(np.array(P['look']['ladder']), e[s], y[s])).sum(); smo = np.log(M.dens_smooth(np.array(P['look']['smooth']), e[s], y[s])).sum(); th = np.log(dens(q, e[s], y[s], bg, rule, odd)).sum()
    print('%s %s%s: look half lnL %.1f (ladder %.1f, smooth %.1f) | B %.1f y0 %.3f g %.3f spread %.2f core width %.3f share %.2f floor %.2f | on the other half, nothing refitted: theory %.1f ladder %.1f smooth %.1f -> theory-smooth %+.1f, theory-ladder %+.1f'%(bg, rule, ' odd' if odd else '', L, P['look']['lnL_ladder'], P['look']['lnL_smooth'], *np.exp(q[:4]), np.exp(q[4]), M.expit(q[7]), M.expit(q[8]), th, lad, smo, th-smo, th-lad), flush=True)
    json.dump(list(q), open('../data/theory_%s_%s%s_look.json'%(bg, rule, '_odd' if odd else ''), 'w'))
