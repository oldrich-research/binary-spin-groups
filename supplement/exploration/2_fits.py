"""Three descriptions of ln R(e): fits to each half and to both, transfer to the other half without refitting, artificial samples from the smooth curve.
usage: 2_fits.py quick | peak SET (look, aside, both) | report | worlds N PROCESSES | abrupt | highest SET | position PROCESSES | third SET
 abrupt: ladder whose rungs change at sharp values of e.  highest: stars on the highest instead of the lowest stable spin"""
import sys; sys.path.insert(0, '.')      # run from the supplement folder: python exploration/2_fits.py
import json, os, sys
import numpy as np
import spinladder as S
from multiprocessing import Pool

e, y, h = S.main_sample(); SEL = {'look': h == 'look', 'aside': h == 'aside', 'both': h != ''}
load = lambda: json.load(open('exploration/fits.json')) if os.path.exists('exploration/fits.json') else {}
def save(key, q, L): d = load(); d[key] = dict(q=list(map(float, q)), lnL=float(L)); json.dump(d, open('exploration/fits.json', 'w'), indent=1)
def draw(q, e, rng):                                                    # artificial stars from the smooth description, inside the window
    w, W, b, f, g = S.tail(q[5:]); u = (e - .4) / .2; m = q[0] + u * (q[1] + u * (q[2] + u * (q[3] + u * q[4]))); v = np.full(len(e), np.nan)
    while np.isnan(v).any():
        k = np.where(np.isnan(v))[0]; n = len(k); a = rng.random(n); c = rng.random(n) < f; x = np.where(a < g, rng.uniform(S.Y0, S.Y1, n), np.where(c, m[k] + w * rng.standard_t(4, n), m[k] + b + W * rng.normal(size=n))); ok = (x > S.Y0) & (x < S.Y1); v[k[ok]] = x[ok]
    return v
def world(k):
    rng = np.random.default_rng(500 + k); d = load(); out = []
    v = draw(np.array(d['smooth both']['q']), e, rng); a = S.fit('smooth', e, v, d['smooth both']['q'], 1)[1]; b = max(S.fit('ladder', e, v, s, 1)[1] for s in (d['ladder both']['q'], None)); out.append(b - a)
    s = SEL['aside']; v = draw(np.array(d['smooth aside']['q']), e[s], rng); z = S.lnl('smooth', d['smooth look']['q'], e[s], v).sum(); out += [S.lnl(m, d[m + ' look']['q'], e[s], v).sum() - z for m in ('ladder', 'peak')]
    return out
def position(a):
    v, below = a; d = load(); q0 = np.array(d['peak both' if below else 'highest both']['q']); i = [0, 2, 3, 4, 5, 6, 7, 8]; full = lambda u: np.r_[u[0], np.log(v), u[1:]]; f = lambda u: -np.log(S.peak(full(u), e, y, below=below) + 1e-300).sum(); st = np.array(S.STEP['peak'])[i]
    o = S.minimize(f, q0[i], method='Nelder-Mead', options=dict(maxiter=700, maxfev=700, xatol=2e-3, fatol=2e-2, initial_simplex=np.vstack([q0[i], q0[i] + np.diag(st)]))); return v, below, -o.fun, o.x
if __name__ == '__main__':
    m = sys.argv[1]
    if m == 'quick':
        for s, k in SEL.items():
            for kind in ('smooth', 'ladder'): q, L = S.fit(kind, e[k], y[k], tries=4); save('%s %s' % (kind, s), q, L); print(kind, s, k.sum(), 'lnL %.1f' % L, flush=True)
    if m == 'peak': k = SEL[sys.argv[2]]; q, L = max((S.fit('peak', e[k], y[k], start=v, tries=1, steps=1500) for v in (None, [3.4, np.log(.305), np.log(.122), 0., -3.3, -1.8, -.07, .3, -1.4])), key=lambda r: r[1]); save('peak ' + sys.argv[2], q, L); print('peak', sys.argv[2], 'lnL %.1f' % L)
    if m == 'report':
        d = load()
        for s, k in SEL.items():
            L = {t: d.get(t + ' ' + s, {}).get('lnL', np.nan) for t in S.DENS}; q = np.array(d['ladder ' + s]['q']); t = np.exp(d['peak ' + s]['q'][:4]) if 'peak ' + s in d else np.full(4, np.nan)
            print('%-6s n %d  ladder-smooth %+.1f  peak-smooth %+.1f | heights %.3f %.3f %.3f  passages %.3f %.3f  logistic width %.3f  core width %.3f  core share %.2f  floor %.2f | B %.1f y0 %.3f g %.3f spread %.2f' % (s, k.sum(), L['ladder'] - L['smooth'], L['peak'] - L['smooth'], *np.exp(q[:3]), q[3], q[4], np.exp(q[5]), np.exp(q[6]), S.expit(q[9]) * (1 - S.expit(q[10])), S.expit(q[10]), *t))
        for a, b in (('look', 'aside'), ('aside', 'look')):
            k = SEL[b]; L = {t: S.lnl(t, d[t + ' ' + a]['q'], e[k], y[k]) for t in S.DENS if t + ' ' + a in d}; sd = lambda u: u.std() * np.sqrt(len(u)); g = {t: L[t] - L['smooth'] for t in L}; print('fitted to %s, scored on %s:' % (a, b), '  '.join('%s-smooth %+.1f +- %.1f' % (t, g[t].sum(), sd(g[t])) for t in g if t != 'smooth'), ' peak-ladder %+.1f +- %.1f' % ((L['peak'] - L['ladder']).sum(), sd(L['peak'] - L['ladder'])) if 'peak' in L else '')
    if m == 'abrupt':
        d = load(); q0 = np.array(d['ladder both']['q']); keep = S.STEP['ladder'][5]; best = -1e9
        for a in np.arange(.345, .39, .005):
            for b in np.arange(.465, .515, .005):                      # sharp passages: scan them, refit the rest
                q = q0.copy(); q[3], q[4], q[5] = a, b, -7.; i = [0, 1, 2, 6, 7, 8, 9, 10]; f = lambda v: -S.lnl('ladder', np.r_[v[:3], a, b, -7., v[3:]], e, y).sum(); L = -f(q[i])
                if L > best: best, start, ab = L, q[i], (a, b)
        a, b = ab; o = S.minimize(lambda v: -S.lnl('ladder', np.r_[v[:3], a, b, -7., v[3:]], e, y).sum(), start, method='Nelder-Mead', options=dict(maxiter=5000, maxfev=5000)); print('sharp passages at %.3f and %.3f: lnL %.1f, with smooth odds %.1f, difference %+.1f' % (a, b, -o.fun, d['ladder both']['lnL'], d['ladder both']['lnL'] + o.fun))
    if m == 'highest':
        d = load(); s = sys.argv[2]; k = SEL[s]; q0 = np.array(d['third ' + s]['q']); f = lambda v, u: -np.log(S.peak(v, e[u], y[u], below=False) + 1e-300).sum(); o = S.minimize(f, q0, args=(k,), method='Nelder-Mead', options=dict(maxiter=1500, maxfev=1500, xatol=1e-3, fatol=1e-2, initial_simplex=np.vstack([q0, q0 + np.diag(S.STEP['peak'])]))); save('highest ' + s, o.x, -o.fun); print('highest stable spin, %s: lnL %.1f (lowest %.1f)  B %.1f y0 %.3f g %.3f spread %.2f' % (s, -o.fun, d['peak ' + s]['lnL'], *np.exp(o.x[:4])))
        if s != 'both': t = {'look': 'aside', 'aside': 'look'}[s]; u = SEL[t]; print('  scored on %s: highest %.1f, lowest %.1f' % (t, -f(o.x, u), S.lnl('peak', d['peak ' + s]['q'], e[u], y[u]).sum()))
    if m == 'position':                                                  # profile of the position y0 of the maximum, all other numbers refitted
        with Pool(int(sys.argv[2])) as p: r = p.map(position, [(v, b) for b in (False, True) for v in (.18, .22, .25, .28, .305, 1 / 3, .36, .40, .46)], chunksize=1)
        for v, b, L, q in r: print('%-8s y0 %.3f  lnL %.1f  B %.1f g %.3f spread %.2f' % ('lowest' if b else 'highest', v, L, np.exp(q[0]), np.exp(q[1]), np.exp(q[2])), flush=True)
    if m == 'third':                                                     # maximum fixed at 1/3 of the spin, stars on the highest stable spin; other eight numbers fitted, twice restarted
        i = [0, 2, 3, 4, 5, 6, 7, 8]; s = sys.argv[2]; k = SEL[s]; full = lambda u: np.r_[u[0], np.log(1 / 3), u[1:]]; f = lambda u, w: -np.log(S.peak(full(u), e[w], y[w], below=False) + 1e-300).sum(); u = np.array([np.log(53.3), np.log(.081), 0., -3.4, -1.3, -.1, .1, -1.2]); st = np.diag(np.array(S.STEP['peak'])[i])
        for _ in range(2): o = S.minimize(f, u, args=(k,), method='Nelder-Mead', options=dict(maxiter=700, maxfev=700, xatol=1e-3, fatol=1e-2, initial_simplex=np.vstack([u, u + st]))); u = o.x
        save('third ' + s, full(u), -o.fun); print('maximum at 1/3, highest spin, %s: lnL %.1f  B %.1f g %.3f spread %.2f core width %.3f' % (s, -o.fun, np.exp(u[0]), np.exp(u[1]), np.exp(u[2]), np.exp(u[3])))
        if s != 'both': t = {'look': 'aside', 'aside': 'look'}[s]; print('  scored on %s without refitting: %.1f' % (t, -f(u, SEL[t])))
    if m == 'worlds':
        n = int(sys.argv[2])
        with Pool(int(sys.argv[3])) as p: G = np.array(p.map(world, range(n), chunksize=1))
        np.savetxt('exploration/worlds.txt', G, fmt='%.2f', header='ladder-smooth refitted | ladder-smooth, peak-smooth with the numbers of the look half on artificial stars of the half set aside'); print('%d artificial smooth samples: refitted ladder gain median %.1f largest %.1f | transferred ladder gain median %.1f largest %.1f | transferred peak gain median %.1f largest %.1f' % (n, np.median(G[:, 0]), G[:, 0].max(), np.median(G[:, 1]), G[:, 1].max(), np.median(G[:, 2]), G[:, 2].max()))
