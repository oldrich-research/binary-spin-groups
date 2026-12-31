"""Fifth sample: as the fourth (fourth_pool.py), but with an error of e of 0.05-0.08.  Counts only, no rotation period."""
import sys, numpy as np
sys.path.insert(0, 'PRIVATE/units/first-look/GAIA_DR4/code')
import vb
from third_build2 import U, S, D4
from scipy.spatial import cKDTree
C = ('source_id', 'ra', 'dec', 'period', 'eccentricity', 'eccentricity_error', 'teff', 'MG', 'phot_g_mean_mag', 'parallax'); d = [vb.load(h) for h in ('look', 'sealed')]; G = {c: np.concatenate([a[c] for a in d]) for c in C}
Z = [np.load(D4+'tars_%s.npz' % h, allow_pickle=True) for h in ('look', 'sealed')]; used = np.concatenate([z['source_id'] for z in Z]+[np.load(S+'fourth.npz')['source_id'], np.load(S+'B.npz', allow_pickle=True)['source_id']])
k = (G['period'] >= 6)&(G['period'] < 20)&(G['eccentricity'] > .18)&(G['eccentricity'] < .62)&(G['eccentricity_error'] >= .05)&(G['eccentricity_error'] < .08)&(G['teff'] >= 5000)&(G['teff'] < 6900)&(G['MG'] > 2.5)&(G['parallax'] < 2.05)&(G['phot_g_mean_mag'] < 13.3)&~np.isin(G['source_id'], used)
i = np.where(k)[0]; i = i[np.unique(G['source_id'][i], return_index=True)[1]]; p = np.load(S+'pool.npz', allow_pickle=True); s, _ = cKDTree(U(p['ra'], p['dec'])).query(U(G['ra'][i], G['dec'][i]), distance_upper_bound=np.radians(4/3600)); i = np.random.default_rng(5).permutation(i[~np.isfinite(s)])
np.savez(S+'fifth.npz', **{a: G[b][i] for a, b in (('source_id', 'source_id'), ('ra', 'ra'), ('dec', 'dec'), ('P', 'period'), ('e', 'eccentricity'), ('ee', 'eccentricity_error'), ('Teff', 'teff'), ('MG', 'MG'), ('G', 'phot_g_mean_mag'))}); print('fifth pool', len(i), 'P < 13 d', (G['period'][i] < 13).sum(), 'median G %.2f e %.2f' % (np.median(G['phot_g_mean_mag'][i]), np.median(G['eccentricity'][i])))
