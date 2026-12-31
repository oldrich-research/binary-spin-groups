"""Frozen descriptions (frozen.json, fitted to Gaia orbits with TESS spins, both halves) scored on samples without Gaia orbits. Nothing is refitted. Likelihoods normalised on the window; 'raw' = without normalisation, as preregistered."""
import json
import numpy as np
import spinladder as S

F = json.load(open('frozen.json')); RG = ((1.02, 1.14), (1.52, 1.72), (2.18, 2.38)); GP = ((1.18, 1.46), (1.78, 2.10)); W = lambda a: sum(np.log(q / p) for p, q in a)
def raw(kind, q, e, y):                                                 # likelihood without the normalisation on the window
    a = S.Y0, S.Y1; w = S.tail(np.array(q)[{'smooth': 5, 'ladder': 6, 'peak': 4}[kind]:]); d = S.DENS[kind](np.array(q), e, y); box = S.box
    try: S.box = lambda F_, m, w_: np.ones_like(np.asarray(m, float)); return np.log(S.DENS[kind](np.array(q), e, y))
    finally: S.box = box
def score(name, e, y, locked=None):
    k = S.window(e, y) & (True if locked is None else ~locked); e, y = e[k], y[k]; L = {m: S.lnl(m, F[m], e, y) for m in F}; r = {m: raw(m, F[m], e, y) for m in F}; n = len(y); C = lambda a: sum(((y > np.log(p)) & (y < np.log(q))).sum() for p, q in a); on, gap = C(RG), C(GP)
    d = lambda a, b: (a - b).sum(); sd = lambda a, b: (a - b).std() * np.sqrt(n)
    print('%-44s n %3d  ladder-smooth %+5.1f +- %.1f (raw %+.1f +- %.1f)  peak-smooth %+5.1f +- %.1f (raw %+.1f)  on groups %d, between %d, density ratio %.2f' % (name, n, d(L['ladder'], L['smooth']), sd(L['ladder'], L['smooth']), d(r['ladder'], r['smooth']), sd(r['ladder'], r['smooth']), d(L['peak'], L['smooth']), sd(L['peak'], L['smooth']), d(r['peak'], r['smooth']), on, gap, on / W(RG) / (max(gap, .5) / W(GP))))
if __name__ == '__main__':
    import tables as T
    t, full = T.other_orbits(); e, y = t['e'], np.log(t['P_orb_d'] / t['P_rot_d']); eb = np.isin(t['orbit'], ['TESS-EB', 'TESS-10K']); lock = eb & (np.abs(y[:, None] - np.log([1, 2, 3])[None]).min(1) < .01); p = t['set'] == 'primary'
    if full:
        w = p & S.window(e, y); print('primary sample in the box: %d systems; left out within 0.01 in ln R of 1, 2 or 3 (eclipse orbits): %d; of the rest orbits from eclipses: %d' % (w.sum(), (w & lock).sum(), (w & ~lock & eb).sum()))
        for n, k in (('primary, preregistered', p), ('  orbits from velocities', p & ~eb), ('  orbits from eclipses', p & eb), ('  published spins', p & (t['spin_from'] != 'this work (TESS)')), ('  spins of this work', p & (t['spin_from'] == 'this work (TESS)')), ('secondary: Gaia orbits, spins not from TESS', t['set'] == 'secondary')): score(n, e[k], y[k], lock[k])
    else: T.skip('the 58 systems with orbits not from Gaia, +5.3 +- 3.2 and +4.3 +- 3.2 of Sec. V (16 of them rest on SB9 or McQuillan et al. 2014)')
    k = T.fetched('kepler_eclipsing.tsv')
    if k is None: T.skip('scores of the earlier model on the Kepler eclipsing binaries (not in the paper)')
    else: score('Kepler eclipsing binaries (seen before)', k['e'], np.log(k['P_orb_d'] / k['P_rot_d'])); k = k[(k['P_orb_d'] >= 6) & (k['P_orb_d'] < 20)]; score('  with P_orb 6-20 d', k['e'], np.log(k['P_orb_d'] / k['P_rot_d']))
