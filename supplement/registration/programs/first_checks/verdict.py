"""The frozen checks of PREDICTION.md on one half. usage: verdict.py look|sealed"""
import sys, json, numpy as np, steps, stair
from modes import mode
from spin_look import hut
from jumps import need
from scipy.optimize import minimize
half = sys.argv[1]
def sl(x, e, lo, hi, bw=.03):
    k = (e >= lo)&(e < hi); m = np.exp(mode(x[k], bw)[0]); rng = np.random.default_rng(0); b = np.array([np.exp(mode(x[k][rng.integers(0, k.sum(), k.sum())], bw)[0]) for _ in range(200)]); return m, k.sum(), np.percentile(b, [16, 84])
def jumps(x, e, f):
    m = f['a'][None]+f['b'][None]*(e[:, None]-stair.E0[None]); g = stair.G(x[:, None], m, f['s']); out = []
    for j, (lo, hi) in enumerate(((.22, .44), (.36, .58))):
        k = (e > lo)&(e < hi)&(g[:, j]+g[:, j+1] > .3); p1, p2, ee = g[k, j], g[k, j+1], e[k]
        def nl(t): q = 1/(1+np.exp(-(ee-t[0])/np.exp(t[1]))); return -np.log(p1*(1-q)+p2*q+1e-9).sum()+.5*((t[1]-np.log(.04))/1)**2
        r = min((minimize(nl, [c, np.log(.03)], method='Nelder-Mead') for c in (.3, .4, .5)), key=lambda r: r.fun); out.append(r.x[0])
    return np.array(out)
x, e = stair.data(half); xl, el = stair.data('look'); fS, fM = stair.fitS(xl, el), stair.fitM(xl, el); n = len(x); print(half, 'stars', n); ok = []
def chk(name, v, lo, hi, extra=''): s = lo <= v <= hi; ok.append(s); print('%-60s %.3f  allowed %.3f..%.3f  %s %s'%(name, v, lo, hi, 'PASS' if s else 'FAIL', extra))
for nm, lo, hi, a, b in (('A1 mode e .20-.32', .20, .32, 1.05, 1.13), ('A2 mode e .37-.46', .37, .46, 1.55, 1.70), ('A3 mode e .49-.57', .49, .57, 2.18, 2.36)): m, k, q = sl(x, e, lo, hi); chk(nm, m, a, b, 'n=%d 16-84%% %.3f..%.3f'%(k, *q))
for nm, a, b, top in (('B1 growth on tread 1 (.19-.23 to .29-.33)', (.19, .23), (.29, .33), 1.12), ('B2 growth on tread 2 (.35-.39 to .42-.47)', (.35, .39), (.42, .47), 1.12), ('B3 growth on tread 3 (.47-.51 to .53-.58)', (.47, .51), (.53, .58), 1.10)): u, v = sl(x, e, *a), sl(x, e, *b); chk(nm, v[0]/u[0], .9, top, 'Hut would give %.2f; modes %.3f %.3f'%(hut(sum(b)/2)/hut(sum(a)/2), u[0], v[0]))
f = stair.fitS(x, e); J = jumps(x, e, f); rng = np.random.default_rng(0); bj = np.array([jumps(x[i], e[i], stair.fitS(x[i], e[i], 80)) for i in (rng.integers(0, n, n) for _ in range(40))]); chk('C1 jump 1->2 at e', J[0], .335, .385, '+-%.3f'%bj[:, 0].std()); chk('C2 jump 2->3 at e', J[1], .455, .510, '+-%.3f'%bj[:, 1].std())
D = stair.logS(fS, x, e)-stair.logM(fM, x, e); chk('D lnL(steps)-lnL(smooth), both fitted on the look half', D.sum(), 10, 1e9, '+-%.1f'%(D.std()*np.sqrt(n)))
r = [need(J[0], 2), need(J[1], 3)]; rb = np.array([[need(np.clip(j[0], .15, .7), 2), need(np.clip(j[1], .15, .7), 3)] for j in bj]); print('E friction ratio r from jump 1: %.2f +- %.2f, from jump 2: %.2f +- %.2f'%(r[0], rb[:, 0].std(), r[1], rb[:, 1].std())); chk('E1 |r1-r2| in sigma', abs(r[0]-r[1])/np.hypot(rb[:, 0].std(), rb[:, 1].std()), 0, 2.5)
z = np.load(steps.H+'tars_%s.npz' % half, allow_pickle=True); R = z['period']/z['t_adopted_period']; ee = z['eccentricity']; k = (z['MG'] > 2.5)&(z['eccentricity_error'] < .05)&(z['teff'] > 5000)&(z['teff'] < 6900)&(z['period'] >= 6)&(z['period'] < 20)&(ee >= .58)&(ee < .70)
c = lambda a, b: ((R[k] >= a)&(R[k] < b)).sum()/np.log(b/a); inn, side = c(2.65, 3.05), (c(2.30, 2.65)+c(3.05, 3.51))/2; print('F step 4, e .58-.70, n=%d: density in 2.65-3.05 %.0f, beside it %.0f per unit ln R'%(k.sum(), inn, side)); chk('F1 density ratio step 4 / beside', inn/max(side, 1e-9), 1.0001, 99)
tr = lambda x: ((x > np.log(1.02))&(x < np.log(1.14))).sum()+((x > np.log(1.52))&(x < np.log(1.72))).sum()+((x > np.log(2.18))&(x < np.log(2.38))).sum(); gp = lambda x: ((x > np.log(1.18))&(x < np.log(1.46))).sum()+((x > np.log(1.78))&(x < np.log(2.10))).sum(); wt = np.log(1.14/1.02)+np.log(1.72/1.52)+np.log(2.38/2.18); wg = np.log(1.46/1.18)+np.log(2.10/1.78)
print('G density on treads / density in gaps, e .18-.60: %.2f (%d on treads, %d in gaps)'%(tr(x)/wt/(gp(x)/wg), tr(x), gp(x))); print('passed %d of %d'%(sum(ok), len(ok)))
