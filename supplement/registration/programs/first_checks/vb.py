"""Spin from line broadening: y = vbroad / v_sync, v_sync = 50.6 km/s R/P_orb. Look half. y(e)/y(circular) = mean spin in units of the orbital rate."""
import glob, sys, csv, numpy as np
from spin_look import hut, peri
RAW = 'PRIVATE/scratch/dr4-first-look/raw/'
def load(half='look', pat='sb'):
    fs = sorted(glob.glob(RAW+'%s_%s_*.csv' % (half, pat))); H = next(csv.reader(open(fs[0]))); rows = []
    for f in fs:
        r = csv.reader(open(f)); next(r); rows += list(r)
    d = {}
    for j, c in enumerate(H):
        col = [x[j] for x in rows]; d[c] = np.array(col) if c == 'solution_type' else np.array([int(x) for x in col], np.int64) if c == 'source_id' else np.array([float(x) if x not in ('', 'null') and x[0] != '(' and x not in('true','false') else np.nan for x in col])
    T = d['teff'].copy(); col = d['phot_bp_mean_mag']-d['phot_rp_mean_mag']; ag = np.nan_to_num(d['ag']); d['col'] = col; d['MG'] = d['phot_g_mean_mag']-ag+5*np.log10(np.maximum(d['parallax'], 1e-3)/100); x = T-5772
    bc = np.where(T > 4000, 6e-2+6.731e-5*x-6.647e-8*x**2+2.859e-11*x**3-7.197e-15*x**4, 1.749+1.977e-3*x+3.737e-7*x**2-8.966e-11*x**3-4.183e-14*x**4); d['L'] = 10**(-.4*(d['MG']+bc-4.74)); d['Rs'] = np.sqrt(d['L'])*(5772/T)**2; d['vs'] = 50.6*d['Rs']/d['period']; return d
if __name__ == '__main__':
    d = load(); P, e, ee = d['period'], d['eccentricity'], d['eccentricity_error']; print('rows', len(P), {k: int((d['solution_type'] == k).sum()) for k in np.unique(d['solution_type'])}); T = d['teff']; y = d['vbroad']/d['vs']
    ok = np.isfinite(y)&(d['parallax'] > 8*d['parallax_error'])&(d['vs'] > 12)&(d['vbroad'] > 0); print('usable v_sync>12', ok.sum(), 'with vbroad', np.isfinite(d['vbroad']).sum(), 'G median', np.median(d['phot_g_mean_mag']))
    for nm, w in (('cool dwarf 4500-6000 logg>4', (T < 6000)&(T > 4500)&(d['MG'] > 3.5)), ('late F 6000-6500', (T >= 6000)&(T < 6500)&(d['MG'] > 1.5)), ('hot 6500-9000', (T >= 6500)&(T < 9000)), ('subgiant T<6000 MG 2-3.5', (T < 6000)&(d['MG'] > 2)&(d['MG'] <= 3.5)), ('giant MG<2 T<5500', (T < 5500)&(d['MG'] <= 2))):
        for lo, hi in ((0, .03), (.03, .08), (.08, .15), (.15, .22), (.22, .3), (.3, .4), (.4, .5), (.5, .65), (.65, .9)):
            k = ok&w&(e >= lo)&(e < hi)&((e < .03)|(e > 4*ee))
            if k.sum() < 12: continue
            q = np.percentile(y[k], [16, 50, 84]); em = np.median(e[k]); print('%-28s e %.3f n=%5d  y 16/50/84 %.2f %.2f %.2f  +-%.3f | Hut %.2f peri %.2f | P med %.1f R %.1f'%(nm, em, k.sum(), *q, 1.25*(q[2]-q[0])/2/np.sqrt(k.sum()), hut(em), peri(em), np.median(P[k]), np.median(d['Rs'][k])))
