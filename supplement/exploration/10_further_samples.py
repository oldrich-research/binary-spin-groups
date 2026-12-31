"""Eq. (2) with its maximum at 1/3 of the spin and the higher stable spin (frozen_third.json, fitted to the main sample only) scored on the Kepler binaries and the 'other orbits'; nothing refitted. This description was found after those samples had been scored with frozen.json."""
import sys; sys.path.insert(0, '.')      # run from the supplement folder: python exploration/10_further_samples.py
import json
import numpy as np
import spinladder as S, tables as T
F = json.load(open('exploration/frozen_third.json')); g = np.arange(.20, .481, .02)
def run(name, e, y):
    w = S.window(e, y); e, y = e[w], y[w]; n = len(e); hi = lambda q: np.log(S.peak(np.array(q), e, y, below=False) + 1e-300); L = dict(third=hi(F['third']), lowest=S.lnl('peak', F['lowest'], e, y), ladder=S.lnl('ladder', F['ladder'], e, y), smooth=S.lnl('smooth', F['smooth'], e, y))
    print('%-28s n %3d ' % (name, n), '  '.join('%s-%s %+.1f +- %.1f' % (a, b, (L[a] - L[b]).sum(), (L[a] - L[b]).std() * np.sqrt(n)) for a, b in (('ladder', 'smooth'), ('third', 'smooth'), ('third', 'ladder'), ('third', 'lowest'))))
    q = np.array(F['third']); p = np.array([hi(np.r_[q[0], np.log(v), q[2:]]).sum() for v in g]); i = np.clip(p.argmax(), 1, len(g) - 2); c = np.polyfit(g[i - 1:i + 2], p[i - 1:i + 2], 2); print('    maximum on this grid near y0 = %.2f, other numbers kept' % (-c[1] / 2 / c[0]))
if __name__ == '__main__':
    k = T.fetched('kepler_eclipsing.tsv'); t, full = T.other_orbits()
    if k is None or not full: T.skip('Kepler binaries and orbits not from Gaia')
    else:
        run('Kepler eclipsing binaries', k['e'], np.log(k['P_orb_d'] / k['P_rot_d'])); y = np.log(t['P_orb_d'] / t['P_rot_d']); lock = np.isin(t['orbit'], ['TESS-EB', 'TESS-10K']) & (np.abs(y[:, None] - np.log([1, 2, 3])[None]).min(1) < .01); p = (t['set'] == 'primary') & ~lock; run('other orbits', t['e'][p], y[p]); p = t['set'] == 'secondary'; run('Gaia orbits, spins not TESS', t['e'][p], y[p])
    print('\nmost frequent R in the new stars and in the main sample'); f = S.table('fourth_sample.tsv'); m = S.table('stars.tsv'); rng = np.random.default_rng(1)
    for a, b, lo, hi in ((.18, .34, .95, 1.30), (.37, .47, 1.42, 1.90), (.49, .60, 2.00, 2.60)):
        r = []
        for t in (f, m):
            R = t['P_orb_d'] / t['P_rot_d']; k = (t['e'] >= a) & (t['e'] < b) & (R > lo) & (R < hi); v = np.log(R[k]); r += [len(v), np.exp(S.mode(v)), np.exp([S.mode(v[rng.integers(0, len(v), len(v))]) for _ in range(300)]).std()]
        print('e %.2f-%.2f  new stars n %d  R %.3f +- %.3f   main sample n %d  R %.3f +- %.3f' % (a, b, *r))
