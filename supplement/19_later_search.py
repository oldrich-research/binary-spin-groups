"""A later search for better fits of the three descriptions to the main sample, made after all scores were known.  The same search for each: N random starts drawn uniformly over wide ranges (start), L-BFGS-B twice, the likelihood of branches.py.  The best fits found stand in later_fits.json; nothing says that they are the best possible.  The first fits (branches.json) remain those of the frozen test and of all other scores of the paper.
usage: 19_later_search.py                       gains with the first fits and with the best fits found (1 s)
       19_later_search.py search N PROCESSES    repeats the search and writes later_search.json (hours; 'later_fits.json' stays)"""
import json, sys
import numpy as np
from multiprocessing import Pool
from scipy.optimize import minimize
import spinladder as S, branches as B
KIND = ('branches', 'constant', 'smooth'); STEP = dict(B.STEP, smooth=S.STEP['smooth']); e, y, _ = S.main_sample()
def start(kind, k):
    r = np.random.default_rng([{'branches': 1, 'constant': 2, 'smooth': 3}[kind], k]); u = r.uniform; t = [u(-3.6, -2), u(-2.2, -.8), u(-.4, .4), u(-1.5, 1.5), u(-2.5, -1)]
    if kind == 'smooth': return np.r_[u(0, 1.15), u(-1, 1, 4), t]
    m = [*u(.18, .62, 2), u(-5, -1)] if kind == 'branches' else u(-2, 2, 2)
    return np.r_[u(0, 1.15, 3), m, u(-1, 7, 3), t]
def fast():                                                             # same functions in closed form, quicker
    from types import SimpleNamespace; from scipy.special import ndtr
    def cdf4(x): v = x / np.sqrt(4 + x * x); return .5 + v * (3 - v * v) / 4
    S.CDF4 = cdf4; S.norm = SimpleNamespace(cdf=ndtr)
def mass(kind, q):                                                      # probability of the box before the cut, for each star
    if kind != 'smooth': _, Z, F = B.parts(kind, q, e, y); return (F * Z).sum(0)
    w, W, b, f, g = S.tail(q[5:]); u = (e - .4) / .2; m = q[0] + u * (q[1] + u * (q[2] + u * (q[3] + u * q[4]))); return (1 - g) * (f * S.box(S.CDF4, m, w) + (1 - f) * S.box(S.norm.cdf, m + b, W)) + g
def cost(kind, q):                                                      # a description that puts (almost) nothing into the box cannot be normalised numerically: excluded for all three alike
    q = np.asarray(q, float); M = mass(kind, q)
    if not M.min() > 1e-9: return 1e6
    v = -B.lnl(kind, q, e, y).sum(); return v if np.isfinite(v) else 1e6
def one(a):
    kind, k = a; s = np.array(STEP[kind]); f = lambda v: cost(kind, v * s); q = start(kind, k) / s
    for _ in range(2): o = minimize(f, q, method='L-BFGS-B', options=dict(maxiter=800, maxfun=30000)); q = o.x
    return kind, k, float(-o.fun), (q * s).tolist()
if __name__ == '__main__':
    if sys.argv[1:2] == ['search']:
        with Pool(int(sys.argv[3]), initializer=fast) as p: R = p.map(one, [(m, k) for k in range(int(sys.argv[2])) for m in KIND], 1)
        json.dump(R, open('later_search.json', 'w'))
        for m in KIND: print(m, 'best lnL found: ' + ' '.join('%.2f' % v for v in sorted((r[2] for r in R if r[0] == m), reverse=True)[:5]))
        sys.exit()
    F = json.load(open('branches.json')); G = json.load(open('later_fits.json')); t = S.table('fifth_sample.tsv'); e2, y2 = t['e'], np.log(t['P_orb_d'] / t['P_rot_d']); w = S.window(e2, y2); x2 = np.sqrt(np.maximum(t['e_err'] ** 2 - .022 ** 2, 0)); sets = (('main sample', (e, y)), ('second set', (e2[w], y2[w], x2[w])))
    first = {m: F[m + ' both']['q'] for m in KIND}; best = {m: G['best of the later search'][m]['q'] for m in KIND}
    def show(name, fb, other, m): print('%-38s branches - %-8s ' % (name, m) + '   '.join('%s %+.1f +- %.1f' % (n, d.sum(), d.std() * len(d) ** .5) for n, d in ((n, B.lnl('branches', fb, *s) - B.lnl(m, other, *s)) for n, s in sets)))
    for n, f in (('first fits (branches.json)', first), ('best of the later search', best)): print('%-38s lnL of the main sample: ' % n + ', '.join('%s %.2f' % (m, B.lnl(m, f[m], e, y).sum()) for m in KIND))
    print('random starts of the later search, each description: %d' % G['random starts for each description'])
    for m in ('constant', 'smooth'): show('first fits', first['branches'], first[m], m); show('best of the later search', best['branches'], best[m], m)
    show('constant weights from another search', first['branches'], G['constant weights from another search']['q'], 'constant')
