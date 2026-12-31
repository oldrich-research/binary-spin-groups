"""Fourth sample: Gaia DR4 orbits of sun-like stars never used before and outside the 500 pc of the TESS rotation survey; spins to be measured by us. Counts only."""
import sys, numpy as np
sys.path.insert(0, 'PRIVATE/units/first-look/GAIA_DR4/code')
import vb
from third_build2 import U, S, D4
from scipy.spatial import cKDTree
d = [vb.load(h) for h in ('look', 'sealed')]; G = {c: np.concatenate([a[c] for a in d]) for c in ('source_id', 'ra', 'dec', 'period', 'eccentricity', 'eccentricity_error', 'teff', 'MG', 'phot_g_mean_mag', 'parallax')}
Z = [np.load(D4+'tars_%s.npz' % h, allow_pickle=True) for h in ('look', 'sealed')]; used = np.concatenate([z['source_id'] for z in Z]); k = (G['period'] >= 6)&(G['period'] < 20)&(G['eccentricity'] > .18)&(G['eccentricity'] < .62)&(G['eccentricity_error'] < .05)&(G['teff'] >= 5000)&(G['teff'] < 6900)&(G['MG'] > 2.5)&~np.isin(G['source_id'], used); print('in range, never matched with the rotation survey', k.sum()); k &= (G['parallax'] < 2.05)&(G['phot_g_mean_mag'] < 13.3); print('beyond ~500 pc and G < 13.3', k.sum())
B = np.load(S+'B.npz', allow_pickle=True); k &= ~np.isin(G['source_id'], B['source_id']); i = np.where(k)[0]; i = i[np.unique(G['source_id'][i], return_index=True)[1]]; p = np.load(S+'pool.npz', allow_pickle=True); s, _ = cKDTree(U(p['ra'], p['dec'])).query(U(G['ra'][i], G['dec'][i]), distance_upper_bound=np.radians(4/3600)); i = i[~np.isfinite(s)]
i = np.random.default_rng(3).permutation(i); np.savez(S+'fourth.npz', **{a: G[b][i] for a, b in (('source_id', 'source_id'), ('ra', 'ra'), ('dec', 'dec'), ('P', 'period'), ('e', 'eccentricity'), ('ee', 'eccentricity_error'), ('Teff', 'teff'), ('MG', 'MG'), ('G', 'phot_g_mean_mag'))}); print('fourth sample pool', len(i), 'median G %.2f e %.2f P %.1f' % (np.median(G['phot_g_mean_mag'][i]), np.median(G['eccentricity'][i]), np.median(G['period'][i])))
