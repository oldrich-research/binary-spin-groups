"""Staircase (tilted treads) against smooth tide curves on e = 0.18-0.60. Same background, same freedom of shares; cross-validated and on other data.
 S: ln R = a_j + b_j (e - e0_j), j = 1..3, shares per e bin.      M: ln R = c0 + c1 lnH + c2 (lnH)^2 (contains Hut, any power of Hut, any friction exponent closely), one or two widths."""
import numpy as np, sys
import steps
from spin_look import hut
EB = np.array([.18, .24, .30, .36, .42, .48, .54, .60]); NB = len(EB)-1; LO, HI = np.log(.7), np.log(3.5); E0 = np.array([.25, .41, .53]); G = steps.G
def data(half='look', src='tars', per='t_adopted_period', P=(6, 20), T=(5000, 6900), eemax=.05):
    z = np.load(steps.H+'%s_%s.npz' % (src, half), allow_pickle=True); d = {k: z[k] for k in z.files}; R = d['period']/d[per]; k = (d['MG'] > 2.5)&(d['eccentricity_error'] < eemax)&(d['period'] >= P[0])&(d['period'] < P[1])&(d['teff'] >= T[0])&(d['teff'] < T[1])&(d['eccentricity'] >= EB[0])&(d['eccentricity'] < EB[-1])&(R > .7)&(R < 3.5); return np.log(R[k]), d['eccentricity'][k]
def fitS(x, e, it=250, tilt=True, R0=(1.09, 1.62, 2.28)):
    ib = np.digitize(e, EB)-1; a = np.log(np.array(R0)); b = np.zeros(3); A = np.full((NB, 4), .25); s = .06
    for _ in range(it):
        m = a[None]+b[None]*(e[:, None]-E0[None]); g = np.c_[np.full(len(x), 1/(HI-LO)), G(x[:, None], m, s)]*A[ib]; t = g.sum(1); w = g/t[:, None]
        for q in range(NB): v = w[ib == q].sum(0)+.3; A[q] = v/v.sum()
        for j in range(3):
            W = w[:, j+1]; u = e-E0[j]; S0, S1, S2 = W.sum(), (W*u).sum(), (W*u*u).sum(); T0, T1 = (W*x).sum(), (W*u*x).sum()
            if tilt: b[j] = np.clip((S0*T1-S1*T0)/(S0*(S2+2e-3)-S1**2), -.5, 1.5)
            a[j] = (T0-b[j]*S1)/S0
        s = np.clip(np.sqrt((w[:, 1:]*(x[:, None]-m)**2).sum()/w[:, 1:].sum()), .02, .2)
    return dict(a=a.copy(), b=b.copy(), A=A, s=s, L=np.log(t).sum())
def logS(f, x, e): ib = np.digitize(e, EB)-1; m = f['a'][None]+f['b'][None]*(e[:, None]-E0[None]); return np.log((np.c_[np.full(len(x), 1/(HI-LO)), G(x[:, None], m, f['s'])]*f['A'][ib]).sum(1))
def fitM(x, e, order=2, it=250):
    ib = np.digitize(e, EB)-1; h = np.log(hut(e)); B = np.array([h**i for i in range(order+1)]).T; best = None
    for c0, k0 in ((-.15, .9), (0., .6), (-.1, .75), (0., 1.)):
        th = np.r_[c0, k0, np.zeros(order-1)] if order else np.array([c0]); A = np.full((NB, 3), 1/3); s1, s2 = .06, .2                      # narrow + wide component on the same curve + background
        for _ in range(it):
            m = B@th; g = np.c_[np.full(len(x), 1/(HI-LO)), G(x, m, s1), G(x, m, s2)]*A[ib]; t = g.sum(1); w = g/t[:, None]
            for q in range(NB): v = w[ib == q].sum(0)+.3; A[q] = v/v.sum()
            W = w[:, 1]/s1**2+w[:, 2]/s2**2; th = np.linalg.solve((B*W[:, None]).T@B+1e-6*np.eye(order+1), (B*W[:, None]).T@x); r = (x-B@th)**2; s1 = np.clip(np.sqrt((w[:, 1]*r).sum()/w[:, 1].sum()), .02, .12); s2 = np.clip(np.sqrt((w[:, 2]*r).sum()/w[:, 2].sum()), .08, .5)
        if best is None or np.log(t).sum() > best['L']: best = dict(th=th, A=A, s1=s1, s2=s2, L=np.log(t).sum(), o=order)
    return best
def logM(f, x, e): ib = np.digitize(e, EB)-1; h = np.log(hut(e)); m = np.array([h**i for i in range(f['o']+1)]).T@f['th']; return np.log((np.c_[np.full(len(x), 1/(HI-LO)), G(x, m, f['s1']), G(x, m, f['s2'])]*f['A'][ib]).sum(1))
def compare(x, e, name, reps=4):
    f = fitS(x, e); c = fitM(x, e); rng = np.random.default_rng(1); D = []
    for r in range(reps):
        fo = rng.integers(0, 5, len(x)); D.append(sum((logS(fitS(x[fo != k], e[fo != k]), x[fo == k], e[fo == k])-logM(fitM(x[fo != k], e[fo != k]), x[fo == k], e[fo == k])).sum() for k in range(5)))
    print('%-34s n=%d treads R %s tilt dlnR/de %s width %.3f | in-sample lnL S-M %+.1f | cross-validated S-M %+.1f +- %.1f'%(name, len(x), np.exp(f['a']).round(3), f['b'].round(2), f['s'], f['L']-c['L'], np.mean(D), np.std(D)), flush=True); return f, c
if __name__ == '__main__':
    for nm, kw in (('TESS periods, T 5000-6900 P 6-20', {}), ('TESS, T 5900-6900', dict(T=(5900, 6900))), ('TESS, T 5000-5900', dict(T=(5000, 5900))), ('TESS, P 6-12', dict(P=(6, 12))), ('TESS, P 12-20', dict(P=(12, 20))), ('TESS, e error < .02', dict(eemax=.02))): f, c = compare(*data(**kw), nm)
    x, e = data(); f = fitS(x, e); print('shares (background, tread 1..3)'); [print('  e %.2f-%.2f'%(EB[q], EB[q+1]), f['A'][q].round(2)) for q in range(NB)]
