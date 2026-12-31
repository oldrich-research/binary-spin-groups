"""Match DR4 spectroscopic orbits with the TESS rotation survey by position. Writes the rows of one half only."""
import sys, numpy as np, pyarrow.feather as F
from scipy.spatial import cKDTree
import vb
H = 'PRIVATE/scratch/dr4-first-look/'
half = sys.argv[1]; d = vb.load(half); u = lambda a, b: np.c_[np.cos(np.radians(b))*np.cos(np.radians(a)), np.cos(np.radians(b))*np.sin(np.radians(a)), np.sin(np.radians(b))]
t = F.read_table(H+'ind/tars2.feather', columns=['ra', 'dec', 'pmra', 'pmdec', 'phot_g_mean_mag', 'adopted_period', 'adopted_period_unc', 'flag_multiple_periods', 'flag_possible_binary', 'final_n_contams', 'flag_doubled_period', 'n_secs', 'n_sec_ratio', 'median_amplitude', 'dr3_source_id']); T = {c: t[c].to_numpy(zero_copy_only=False) for c in t.column_names}
tr = cKDTree(u(T['ra'], T['dec'])); s, j = tr.query(u(d['ra'], d['dec']), distance_upper_bound=np.radians(4/3600)); k = np.isfinite(s); k[k] &= np.abs(T['phot_g_mean_mag'][j[k]]-d['phot_g_mean_mag'][k]) < .4
o = {c: v[k] for c, v in d.items()}; o.update({'t_'+c: v[j[k]].astype(float) if c != 'dr3_source_id' else v[j[k]] for c, v in T.items()}); o['sep'] = s[k]*206265; np.savez(H+'tars_%s.npz' % half, **o); print(half, 'orbits', len(k), 'matched', k.sum(), 'median sep arcsec', np.median(o['sep']))
