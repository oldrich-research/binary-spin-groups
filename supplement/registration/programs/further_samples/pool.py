"""Pool for own spin measurements: orbits not from Gaia, never used stars, in range, sun-like, no published spin. Plus 150 used stars as calibration (their TESS survey period is the target)."""
import numpy as np, sys
sys.path.insert(0, 'PRIVATE/units/first-look/GAIA_DR4/code')
from vtsv import tab, num
from third_build2 import U, X, S, D4, give
from scipy.spatial import cKDTree
import vb
z = {k: v for k, v in np.load(S+'third.npz', allow_pickle=True).items()}; Pr, sp = give(z['ra'], z['dec'], z['Prot'].copy(), z['spin'].astype('U8').copy()); T, M = z['Teff'].copy(), z['MG'].copy()
q = tab(X+'rowan.tsv'); ra, de, c0, gm = (num(q[c]) for c in ('RAJ2000', 'DEJ2000', 'BP-RPcor', 'GMag')); s, i = cKDTree(U(ra, de)).query(U(z['ra'], z['dec']), distance_upper_bound=np.radians(4/3600)); k = np.isfinite(s)&~np.isfinite(T); T[k] = np.interp(np.nan_to_num(c0[i[k]], nan=9), [.4, .5, .65, .82, .98, 1.2, 1.5], [6900, 6500, 6050, 5770, 5300, 4800, 4200]); M[k] = gm[i[k]]
q2 = tab(X+'ttt.tsv'); t2 = dict(zip(q2['TIC'], num(q2['Teff']))); k = (z['src'] == 'TESS-10K')&~np.isfinite(T); T[k] = [t2.get(n, np.nan) for n in z['name'][k]]
d = [vb.load(h) for h in ('look', 'sealed')]; ga, gd, gt, gM = (np.concatenate([a[c] for a in d]) for c in ('ra', 'dec', 'teff', 'MG')); s, i = cKDTree(U(ga, gd)).query(U(z['ra'], z['dec']), distance_upper_bound=np.radians(4/3600)); k = np.isfinite(s); T[k], M[k] = gt[i[k]], gM[i[k]]
f = (z['P'] >= 6)&(z['P'] < 20)&(z['e'] > .18)&(z['e'] < .62)&~z['dup']&~z['seen']&~np.isfinite(Pr); ok = f&~((T < 4900)|(T > 7000))&~(M < 2)
eb = np.isin(z['src'], ['TESS-EB', 'TESS-10K', 'ASAS-SN']); rng = np.random.default_rng(7)
np.savez(S+'pool.npz', **{c: z[c][ok] for c in ('src', 'name', 'ra', 'dec', 'P', 'e', 'ee')}, Teff=T[ok], MG=M[ok], eb=eb[ok]); print('pool', ok.sum(), {str(a): int((z['src'][ok] == a).sum()) for a in np.unique(z['src'][ok])}, 'temperature unknown', (~np.isfinite(T[ok])).sum())
Z = [np.load(D4+'tars_%s.npz' % h, allow_pickle=True) for h in ('look', 'sealed')]; c = {k: np.concatenate([y[k] for y in Z]) for k in ('ra', 'dec', 'period', 'eccentricity', 'eccentricity_error', 'teff', 'MG', 't_adopted_period', 'phot_g_mean_mag')}; k = np.where((c['MG'] > 2.5)&(c['teff'] > 5000)&(c['teff'] < 6900)&(c['period'] >= 6)&(c['period'] < 20)&(c['eccentricity'] > .18)&(c['eccentricity'] < .62)&(c['eccentricity_error'] < .05))[0]; k = rng.choice(k, 150, replace=False); np.savez(S+'calib.npz', ra=c['ra'][k], dec=c['dec'][k], P=c['period'][k], e=c['eccentricity'][k], Pt=c['t_adopted_period'][k], G=c['phot_g_mean_mag'][k])
