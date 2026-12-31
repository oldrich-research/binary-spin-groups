"""Steps against a smooth curve in ln R(e), R = P_orb/P_rot.
 Model T: peaks at fixed ln R_j (j=1..J), shares free in each e bin, common width, flat background.
 Model C: one ridge of any shape: ln R = piecewise linear in e with free knots, common width, flat background with free share in each e bin.
 Both by EM; compared by likelihood on other data (cross-validation, sealed half)."""
import numpy as np
EB = np.array([.12, .19, .26, .33, .39, .45, .52, .60, .70]); LO, HI = np.log(.6), np.log(4.); NB = len(EB)-1
H = 'PRIVATE/scratch/dr4-first-look/'
def sample(half='look', P=(6, 20), T=(5000, 6700), eemax=.05, src='tars'):
    z = np.load(H+'%s_%s.npz' % (src, half), allow_pickle=True); d = {k: z[k] for k in z.files}; R = d['period']/d['t_adopted_period']; k = (d['MG'] > 2.5)&(d['eccentricity_error'] < eemax)&(d['period'] >= P[0])&(d['period'] < P[1])&(d['teff'] >= T[0])&(d['teff'] < T[1])&(d['eccentricity'] >= EB[0])&(d['eccentricity'] < EB[-1])&(R > .6)&(R < 4)
    return np.log(R[k]), d['eccentricity'][k], {c: v[k] for c, v in d.items()}
G = lambda x, m, s: np.exp(-.5*((x-m)/s)**2)/s/2.50663
def fitT(x, e, R0=(1.1, 1.65, 2.25), s0=.05, it=300, fixed=None):
    ib = np.digitize(e, EB)-1; m = np.log(np.array(R0, float)); J = len(m); A = np.full((NB, J+1), 1/(J+1)); s = s0
    for _ in range(it):
        g = np.c_[np.full(len(x), 1/(HI-LO)), G(x[:, None], m[None], s)]*A[ib]; t = g.sum(1); w = g/t[:, None]
        for b in range(NB): q = w[ib == b].sum(0)+.3; A[b] = q/q.sum()
        W = w[:, 1:].sum(0)
        if fixed is None: m = (w[:, 1:]*x[:, None]).sum(0)/W
        s = np.clip(np.sqrt((w[:, 1:]*(x[:, None]-m)**2).sum()/W.sum()), .015, .2)
    return dict(m=m, s=s, A=A, L=np.log(t).sum(), n=len(x))
def logT(f, x, e): ib = np.digitize(e, EB)-1; return np.log((np.c_[np.full(len(x), 1/(HI-LO)), G(x[:, None], f['m'][None], f['s'])]*f['A'][ib]).sum(1))
KN = np.array([.12, .2, .28, .34, .4, .46, .54, .7])
def basis(e): return np.array([np.interp(e, KN, np.eye(len(KN))[i]) for i in range(len(KN))]).T
def fitC(x, e, it=300):
    from spin_look import hut
    ib = np.digitize(e, EB)-1; B = basis(e); best = None
    for c0, k0 in ((.85, 1.), (.95, .6), (1., 1.), (.8, .8)):
        th = np.log(c0)+k0*np.log(hut(KN)); a = np.full(NB, .5); s = .1
        for _ in range(it):
            g1 = a[ib]*G(x, B@th, s); g0 = (1-a[ib])/(HI-LO); t = g0+g1; w = g1/t; n = np.bincount(ib, minlength=NB); a = (np.bincount(ib, w, NB)+.3)/(n+.6); th = np.linalg.solve((B*w[:, None]).T@B+1e-3*np.eye(len(KN)), (B*w[:, None]).T@x+1e-3*th); s = np.clip(np.sqrt((w*(x-B@th)**2).sum()/w.sum()), .015, .5)
        L = np.log(t).sum()
        if best is None or L > best['L']: best = dict(th=th, s=s, a=a, L=L, n=len(x))
    return best
def logC(f, x, e): ib = np.digitize(e, EB)-1; return np.log(f['a'][ib]*G(x, basis(e)@f['th'], f['s'])+(1-f['a'][ib])/(HI-LO))
if __name__ == '__main__':
    x, e, d = sample(); print('n', len(x)); f = fitT(x, e); c = fitC(x, e); rng = np.random.default_rng(0); bs = []
    for _ in range(100): i = rng.integers(0, len(x), len(x)); bs.append(np.r_[fitT(x[i], e[i], np.exp(f['m']), f['s'], 60)['m'], 0])
    bs = np.exp(np.array(bs)); print('steps R', np.exp(f['m']).round(4), '+-', bs.std(0)[:3].round(4), 'width', round(f['s'], 4), 'L', round(f['L'], 1)); print('ridge', np.exp(c['th']).round(3), 'at e', KN, 'width', round(c['s'], 3), 'L', round(c['L'], 1))
    print('shares by e bin (background, step1..3):'); [print('  %.2f-%.2f'%(EB[b], EB[b+1]), f['A'][b].round(2)) for b in range(NB)]
    for J, R0 in ((1, (1.1,)), (2, (1.1, 1.65)), (3, (1.1, 1.65, 2.25)), (4, (1.1, 1.65, 2.25, 2.8)), (5, (1.1, 1.65, 2.25, 2.8, 3.3))): g = fitT(x, e, R0); print('J', J, 'L %.1f'%g['L'], np.exp(g['m']).round(3), 'w %.3f'%g['s'])
    cv = []
    for r in range(5):
        fo = rng.integers(0, 5, len(x))
        for k in range(5): a, b = fo != k, fo == k; cv.append((logT(fitT(x[a], e[a]), x[b], e[b])-logC(fitC(x[a], e[a]), x[b], e[b])).sum())
    print('cross-validated lnL(steps)-lnL(any smooth ridge) per full sample: %.1f'%(np.sum(cv)/5))
